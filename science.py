import os
import re
import sys
import time
import json
import hashlib
import quopri
import requests
import feedparser
import xml.etree.ElementTree as ET
from datetime import datetime
from dotenv import load_dotenv
from dateutil.parser import parse as parse_date
from openai import OpenAI, OpenAIError

"""
Science RSS -> Abstract fetch (Crossref/PubMed) -> LLM要約(日本語、OpenAI 互換 API) -> Discord Webhook 投稿
- Quoted-Printable(QP)を自動デコード
- 文字列の再パース(「Key: Value」)を廃止し、辞書から直接Markdownを生成
- 再試行つきWebhook送信
"""

# =====================
# 環境変数の読み込み
# =====================
load_dotenv()

rss_url = os.getenv("RSS_URL", "default_rss_url")
webhook_urls = [u.strip() for u in os.getenv("WEBHOOK_URLS", "default_webhook_urls").split(",") if u.strip()]
hash_file_path = os.getenv("HASH_FILE_PATH", "latest_entry_hash.txt")

HEADERS = {
    "User-Agent": os.getenv(
        "USER_AGENT",
        "DOIScraperBot/1.0 (mailto:your-email@example.com)",
    )
}

# =====================
# LLM 設定（OpenAI 互換。例: 研究室の LiteLLM 経由で GPT / Claude / Gemini を切り替え）
# =====================

LLM_BASE_URL = (os.getenv("LLM_BASE_URL") or "").strip()
LLM_API_KEY = (os.getenv("LLM_API_KEY") or "").strip()
LLM_MODEL = (os.getenv("LLM_MODEL") or "").strip()
LLM_TIMEOUT_SECONDS = 120
LLM_MAX_RETRIES = 2

# 設定が欠けていれば、何もせずに終了する（値そのものは表示しない）
_missing_settings = [
    name
    for name, value in (("LLM_BASE_URL", LLM_BASE_URL), ("LLM_API_KEY", LLM_API_KEY), ("LLM_MODEL", LLM_MODEL))
    if not value
]
if _missing_settings:
    print(f"Error: required settings are missing or empty: {', '.join(_missing_settings)}")
    sys.exit(1)
if not LLM_BASE_URL.startswith(("http://", "https://")):
    print("Error: LLM_BASE_URL must start with http:// or https://")
    sys.exit(1)

SYSTEM_INSTRUCTION = """
あなたは高度な英語-日本語翻訳者です。提供された英語の論文要旨を学術的な聴衆に向けて日本語に要約してください。要約は100文字以内に抑え、論文の核心を簡潔に表現してください。文字数の制限は論文の内容の複雑さによって柔軟に調整可能です。要約が不可能な場合、または「Abstract not found.」と入力された場合は、「要約なし」と返してください。論文要旨が短い場合、直接的な日本語訳を提供してください。プロセスの結果として、要約または翻訳されたテキストのみを返すようにしてください。「要旨:」という見出しを付けることは禁止します。
"""

llm_client = OpenAI(
    base_url=LLM_BASE_URL,
    api_key=LLM_API_KEY,
    timeout=LLM_TIMEOUT_SECONDS,
    max_retries=LLM_MAX_RETRIES,
)

# 出版社から要旨が得られなかった記事（LLM の失敗ではない）は、LLM を呼ばずにこれを投稿する
NO_ABSTRACT = "要約なし"
NO_ABSTRACT_INPUTS = {"", "Abstract not found.", "Abstract found but empty after cleaning."}


class GenerationError(Exception):
    """LLM の呼び出しは終わったが、使える文章が返らなかった。"""


def generate_text(prompt: str) -> str:
    """空でない応答だけを返す。失敗したら OpenAIError / GenerationError を送出する。"""
    response = llm_client.chat.completions.create(
        model=LLM_MODEL,
        messages=[
            {"role": "system", "content": SYSTEM_INSTRUCTION},
            {"role": "user", "content": prompt},
        ],
    )
    if not response.choices:
        raise GenerationError("the response has no choices")
    choice = response.choices[0]
    text = choice.message.content
    if not isinstance(text, str) or not text.strip():
        raise GenerationError(f"the response is empty (finish_reason={choice.finish_reason})")
    return text


def describe_llm_error(error):
    """Short description of an LLM failure for the log, with the API key masked."""
    status = getattr(error, "status_code", None)
    message = " ".join(str(error).replace(LLM_API_KEY, "***").split())[:300]
    return type(error).__name__ + (f" (HTTP {status})" if status else "") + f": {message}"


# ---- Discord posting (issue #2) ----
DISCORD_TIMEOUT_SECONDS = 15
DISCORD_MAX_ATTEMPTS = 5
DISCORD_MAX_RETRY_AFTER_SECONDS = 60


class PostError(Exception):
    """A Discord post failed: a permanent error (4xx other than 429), or retries ran out."""


def _retry_after_seconds(response):
    value = response.headers.get("Retry-After")
    if value is None:
        try:
            value = response.json().get("retry_after")
        except (ValueError, AttributeError):
            value = None
    try:
        seconds = float(value)
    except (TypeError, ValueError):
        seconds = 1.0
    return min(max(seconds, 0.0), DISCORD_MAX_RETRY_AFTER_SECONDS)


def post_to_discord(url, payload):
    """Post one message. Returns on 200/204. Retries 429 (after Retry-After), 5xx and
    network errors, up to DISCORD_MAX_ATTEMPTS attempts in total; any other status
    (including 3xx) fails at once. Raises PostError on failure.
    The webhook URL is never printed (it contains the webhook token)."""
    for attempt in range(1, DISCORD_MAX_ATTEMPTS + 1):
        try:
            # No redirects: a 200 from some other page must not count as a post.
            response = requests.post(url, json=payload, timeout=DISCORD_TIMEOUT_SECONDS, allow_redirects=False)
        except requests.RequestException as e:
            problem, wait = type(e).__name__, 2 ** (attempt - 1)
        else:
            if response.status_code in (200, 204):
                return
            if response.status_code == 429:
                problem, wait = "HTTP 429", _retry_after_seconds(response)
            elif response.status_code >= 500:
                problem, wait = f"HTTP {response.status_code}", 2 ** (attempt - 1)
            else:
                raise PostError(f"HTTP {response.status_code}")  # status only: the reason text comes from the server
        if attempt == DISCORD_MAX_ATTEMPTS:
            raise PostError(f"{problem}, gave up after {DISCORD_MAX_ATTEMPTS} attempts")
        print(f"Discord post failed ({problem}); retrying in {wait:g} s ({attempt}/{DISCORD_MAX_ATTEMPTS})")
        time.sleep(wait)


# Record of (webhook, article) pairs already posted in an unfinished run, so a rerun after a
# failed post continues where it stopped instead of posting the same articles again.
# It lives next to the state file and is deleted once the state file has been saved.
def posted_record_path(state_path):
    return state_path + ".posted.json"


def webhook_id(url):
    """Short, non-secret identifier of a webhook (the URL itself contains its token)."""
    return hashlib.sha256(url.strip().encode()).hexdigest()[:12]


def load_posted(path):
    """Pairs already posted. A missing file means none; an unreadable one stops the run
    (keeping the file), since treating it as empty would post everything again."""
    try:
        with open(path, encoding="utf-8") as f:
            data = json.load(f)
    except FileNotFoundError:
        return set()
    except ValueError:
        data = None
    posted = data.get("posted") if isinstance(data, dict) else None
    if not isinstance(posted, list) or not all(isinstance(x, str) for x in posted):
        raise PostError(f"cannot read the posted record {os.path.basename(path)}; check it, or delete it to post everything again")
    return set(posted)


def article_key(link, title):
    """Identify an article in the posted record: its link, or its title if it has no real link."""
    link = (link or "").strip()
    return link if link.startswith(("http://", "https://")) else "title:" + (title or "")


def save_posted(path, posted):
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump({"posted": sorted(posted)}, f, ensure_ascii=False, indent=1)
    os.replace(tmp, path)


def remove_posted_record(path):
    try:
        os.remove(path)
    except FileNotFoundError:
        pass


# =====================
# RSS ハッシュ管理
# =====================

def get_latest_entry_hash(rss_data):
    latest_entry = rss_data["entries"][0]
    unique_str = latest_entry.get("title", "") + latest_entry.get("published", "")
    return hashlib.md5(unique_str.encode()).hexdigest()


def save_latest_entry_hash(hash_str, path):
    with open(path, "w") as f:
        f.write(hash_str)


def read_latest_entry_hash(path):
    if os.path.exists(path):
        with open(path, "r") as f:
            return f.read()
    return None


# =====================
# RSS 取得
# =====================

def get_latest_articles_from_rss(feed_url, hash_file_path):
    feed = feedparser.parse(feed_url)
    current_hash = get_latest_entry_hash(feed)
    previous_hash = read_latest_entry_hash(hash_file_path)

    if current_hash == previous_hash:
        print("No new entries, skipping processing.")
        return [], False

    articles = []
    for entry in feed.entries:
        doi = entry.get("dc_identifier", "").split("doi:")[-1].strip()
        title = entry.title
        updated = entry.get("updated", "No date available")
        parsed_date = parse_date(updated) if updated != "No date available" else "Date unavailable"
        authors = entry.get("author", "Authors not listed")
        url = entry.link
        articles.append({
            "DOI": doi,
            "Title": title,
            "Authors": authors,
            "Date": parsed_date,
            "URL": url,
        })
    return articles, True


# =====================
# Abstract 取得 (Crossref / PubMed)
# =====================

def get_crossref_abstract(doi: str, headers: dict) -> str | None:
    """Crossref からアブストラクト取得。HTMLタグはここでは除去しない。"""
    api_url = f"https://api.crossref.org/works/{doi}"
    print(f"Requesting Crossref: {api_url}")
    try:
        response = requests.get(api_url, headers=headers, timeout=10)
        response.raise_for_status()
        try:
            data = response.json()
        except json.JSONDecodeError:
            print(f"Error: Failed to decode JSON response from Crossref for DOI {doi}.")
            return None
        message = data.get("message")
        if not message:
            print("Could not find 'message' key in Crossref response.")
            return None
        abstract = message.get("abstract")
        if abstract:
            print(f"Abstract found via Crossref for DOI {doi}.")
            return abstract
        print(f"Abstract not found in Crossref metadata for DOI {doi}.")
        return None
    except requests.exceptions.Timeout:
        print(f"Error: Request timed out fetching Crossref for DOI {doi}.")
        return None
    except requests.exceptions.HTTPError as http_err:
        print(f"Crossref HTTP error for DOI {doi}: {http_err} - Status: {response.status_code}")
        return None
    except requests.exceptions.RequestException as req_err:
        print(f"Crossref request error for DOI {doi}: {req_err}")
        return None
    except Exception as e:
        print(f"Unexpected error during Crossref fetch for DOI {doi}: {e}")
        return None


def get_pubmed_abstract(doi: str, headers: dict) -> str | None:
    """PubMed E-utilities で DOI -> PMID -> Abstract を取得。"""
    print(f"Attempting PubMed search for DOI: {doi}")

    # --- ESearch: DOI -> PMID ---
    esearch_base = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
    email_match = re.search(r"mailto:([^)]+)", headers.get("User-Agent", ""))
    email = email_match.group(1) if email_match else "unknown@example.com"
    esearch_params = {"db": "pubmed", "term": doi, "retmode": "json", "tool": "DOIScraperBot", "email": email}

    pmid = None
    try:
        time.sleep(0.4)  # NCBI rate limits
        response_search = requests.get(esearch_base, params=esearch_params, headers=headers, timeout=15)
        response_search.raise_for_status()
        try:
            search_data = response_search.json()
        except json.JSONDecodeError:
            print(f"Error: Failed to decode JSON from PubMed ESearch for DOI {doi}.")
            return None
        id_list = search_data.get("esearchresult", {}).get("idlist", [])
        if not id_list:
            print(f"No PubMed ID (PMID) found for DOI: {doi}")
            return None
        pmid = id_list[0]
        print(f"Found PMID: {pmid} for DOI: {doi}")
    except requests.exceptions.Timeout:
        print(f"Error: Timeout during PubMed ESearch for DOI {doi}.")
        return None
    except requests.exceptions.HTTPError as http_err:
        print(f"PubMed ESearch HTTP error for DOI {doi}: {http_err} - Status: {response_search.status_code}")
        return None
    except requests.exceptions.RequestException as req_err:
        print(f"PubMed ESearch request error for DOI {doi}: {req_err}")
        return None
    except Exception as e:
        print(f"Unexpected error during PubMed ESearch for DOI {doi}: {e}")
        return None

    # --- EFetch: PMID -> Abstract(XML) ---
    print(f"Fetching abstract from PubMed using PMID: {pmid}")
    efetch_base = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
    efetch_params = {
        "db": "pubmed",
        "id": pmid,
        "retmode": "xml",
        "rettype": "abstract",
        "tool": "DOIScraperBot",
        "email": email,
    }

    try:
        time.sleep(0.4)
        response_fetch = requests.get(efetch_base, params=efetch_params, headers=headers, timeout=15)
        response_fetch.raise_for_status()
        try:
            xml_root = ET.fromstring(response_fetch.text)
            abstract_elements = xml_root.findall(".//AbstractText")
            if not abstract_elements:
                print(f"Abstract text not found in PubMed XML for PMID: {pmid}")
                return None
            abstract_parts = []
            for elem in abstract_elements:
                text = elem.text
                label = elem.get("Label")
                if text:
                    part = f"{label}: {text.strip()}" if label else text.strip()
                    abstract_parts.append(part)
            full_abstract = "\n".join(abstract_parts)
            if full_abstract:
                print(f"Abstract found via PubMed for PMID: {pmid}.")
                return full_abstract
            print(f"Abstract text empty in PubMed XML for PMID: {pmid}")
            return None
        except ET.ParseError:
            print(f"Error: Failed to parse XML from PubMed EFetch for PMID {pmid}.")
            return None
        except Exception as parse_err:
            print(f"Error during PubMed XML parsing for PMID {pmid}: {parse_err}")
            return None
    except requests.exceptions.Timeout:
        print(f"Error: Timeout during PubMed EFetch for PMID {pmid}.")
        return None
    except requests.exceptions.HTTPError as http_err:
        print(f"PubMed EFetch HTTP error for PMID {pmid}: {http_err} - Status: {response_fetch.status_code}")
        return None
    except requests.exceptions.RequestException as req_err:
        print(f"PubMed EFetch request error for PMID {pmid}: {req_err}")
        return None
    except Exception as e:
        print(f"Unexpected error during PubMed EFetch for PMID {pmid}: {e}")
        return None


# =====================
# テキストユーティリティ
# =====================

def decode_qp_if_needed(s: str) -> str:
    """Quoted-Printableの痕跡があればUTF-8としてデコード"""
    if not isinstance(s, str):
        return s
    if re.search(r"=\r?\n|=[0-9A-F]{2}", s, re.IGNORECASE):
        try:
            return quopri.decodestring(s).decode("utf-8", errors="replace")
        except Exception:
            return s
    return s


def sanitize_text(s: str) -> str:
    return decode_qp_if_needed(s).strip() if isinstance(s, str) else s


def format_date_for_md(d) -> str:
    if isinstance(d, datetime):
        return d.isoformat()
    return str(d)


def format_authors(info):
    authors = str(info.get("Authors", "Authors not listed")).replace("\n", "")
    author_names = [a.strip() for a in authors.split(",") if a.strip()]
    if len(author_names) > 4:
        formatted = f"{author_names[0]}, {author_names[1]}, {author_names[2]} et al."
    else:
        formatted = ", ".join(author_names) if author_names else "Authors not listed"
    return [formatted]


def build_discord_markdown(info: dict, abstract_ja: str) -> str:
    title = sanitize_text(info.get("Title", "(No title)"))
    authors_line = format_authors(info)[0]
    date_str = format_date_for_md(info.get("Date", "Date unavailable"))
    url = info.get("URL", "")
    abstract_block = sanitize_text(abstract_ja) or "要約なし"
    abstract_block = "\n".join([ln for ln in abstract_block.splitlines() if ln.strip()])
    md = (
        f"- **{title}**\n"
        f" {authors_line}\n"
        f" {date_str}\n"
        f" ```{abstract_block}```\n"
        f" {url}\n"
    )
    return md


# =====================
# Discord 投稿
# =====================

def generate_and_send_messages(extracted_info, webhook_urls):
    count = 1
    posted_path = posted_record_path(hash_file_path)
    posted = load_posted(posted_path)
    hooks = [(url.strip(), webhook_id(url)) for url in webhook_urls if url.strip()]
    if not hooks:
        raise PostError("no webhook URL is configured (WEBHOOK_URLS)")

    # 第 1 段階: 先に全記事の要約を作る。LLM が失敗したら例外がここから上に伝わり、
    # 何も投稿されず、ハッシュも保存されない。障害の回復後に再実行すれば重複なく回収できる。
    # 前回の途中で終わった実行で、すべての送信先に投稿済みの記事はとばす。
    messages_to_post = []
    for info in extracted_info:
        print(count)
        count += 1

        key_of_article = article_key(info.get("URL"), info.get("Title", ""))
        if all(f"{hid}|{key_of_article}" in posted for _, hid in hooks):
            print(f"Already posted, skipping: {info.get('Title')}")
            continue

        # 英文アブストラクト(または"Abstract not found.")
        abstract_en = str(info.get("summary", "Abstract not found."))
        abstract_en = sanitize_text(abstract_en)

        if abstract_en.strip() in NO_ABSTRACT_INPUTS:
            # 出版社から要旨が得られなかった: LLM を呼ばずに「要約なし」
            abstract_ja = NO_ABSTRACT
        else:
            # LLM で和訳・要約
            abstract_ja = sanitize_text(generate_text(abstract_en))
            if not abstract_ja:
                # 整形（quoted-printable の復号など）で空になった応答も生成失敗とする
                raise GenerationError("the response is empty after sanitize_text()")
        print(abstract_ja)  # debug

        discord_message = build_discord_markdown(info, abstract_ja)
        print(discord_message)  # debug
        messages_to_post.append((key_of_article, discord_message))

    # 第 2 段階: Discord に投稿する。失敗した投稿（PostError）の時点で止める。
    # 成功した投稿は先に記録するので、再実行では残りだけを投稿する。
    for key_of_article, discord_message in messages_to_post:
        payload = {"content": discord_message}
        for url, hid in hooks:
            key = f"{hid}|{key_of_article}"
            if key in posted:
                continue
            post_to_discord(url, payload)
            posted.add(key)
            save_posted(posted_path, posted)

        time.sleep(1)  # rate-limit


# =====================
# メイン
# =====================

def main():
    articles, has_new_entries = get_latest_articles_from_rss(rss_url, hash_file_path)
    if not has_new_entries:
        print("No new RSS entries found.")
        return

    extracted_info = []
    processed_count = 0

    print(f"Found {len(articles)} new articles. Processing all...")
    for article in articles:
        doi = article.get("DOI")
        if not doi:
            print(f"Skipping article with missing DOI: {article.get('Title')}")
            continue

        print(f"\nProcessing article: {article.get('Title')} (DOI: {doi})")
        abstract = None

        # 1) Crossref
        abstract = get_crossref_abstract(doi, HEADERS)

        # 2) Crossrefで無ければPubMed
        if abstract is None:
            print("Abstract not found via CrossRef, trying PubMed...")
            time.sleep(0.5)
            abstract = get_pubmed_abstract(doi, HEADERS)

        # 3) Crossref由来のタグっぽい場合は除去
        if abstract and isinstance(abstract, str):
            if abstract.strip().startswith("<"):
                print("Cleaning potential tags from abstract...")
                cleaned = re.sub("<[^>]*>", "", abstract).strip()
                abstract = cleaned if cleaned else "Abstract found but empty after cleaning."
        if abstract == "Abstract not found.":
            abstract = None

        # 4) なお取れない場合のデフォルト
        if abstract is None:
            print(f"Abstract could not be retrieved for DOI {doi} from any source.")
            article["summary"] = "Abstract not found."
        else:
            print("Successfully obtained abstract.")
            article["summary"] = abstract

        extracted_info.append(article)
        processed_count += 1
        time.sleep(1)

    print(f"\nFinished processing {processed_count} articles.")

    if extracted_info:
        print("Sending messages to Discord...")
        try:
            generate_and_send_messages(extracted_info, webhook_urls)
        except (OpenAIError, GenerationError) as e:
            print(f"Error: LLM generation failed ({describe_llm_error(e)}). Nothing was posted in this run and the hash was not saved.")
            sys.exit(1)
        except PostError as e:
            print(f"Error: Discord posting stopped ({e}). The hash was not saved; rerun to post the remaining articles.")
            sys.exit(1)
        # 成功後にハッシュを保存。保存できなければ失敗として終える
        # （投稿済み記録は残るので、再実行しても重複投稿はしない）
        try:
            save_latest_entry_hash(get_latest_entry_hash(feedparser.parse(rss_url)), hash_file_path)
        except Exception as e:
            print(f"Error: failed to save latest hash ({type(e).__name__}: {e}); rerun to finish.")
            sys.exit(1)
        remove_posted_record(posted_record_path(hash_file_path))


if __name__ == "__main__":
    main()
