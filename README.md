# Science Article Digest Bot

This bot automatically fetches the latest articles from the *Science* journal RSS feed, retrieves their abstracts from Crossref (falling back to PubMed), summarizes the abstracts in Japanese with an LLM reached through an OpenAI-compatible endpoint (for example a [LiteLLM](https://github.com/BerriAI/litellm) proxy serving GPT, Claude or Gemini models), and posts these summaries to a specified Discord channel.

## Setup

### Prerequisites

- Python 3.10 or newer
- An active internet connection
- An OpenAI-compatible chat completions endpoint and an API key for it

Tested on Python 3.12.3 with `openai` 3.59.0, `feedparser` 6.0.11, `requests` 2.32.3, `python-dotenv` 1.2.2 and `python-dateutil` 2.9.0.post0.
- A Discord server with a webhook URL

### Installation

1. **Clone the Repository:**

```bash
git clone <repository-url>
cd <repository-name>
```

2. **Install Dependencies:**

Create a virtual environment and install the required Python packages.

```bash
python -m venv venv
source venv/bin/activate  # On Windows, use `venv\Scripts\activate`
pip install -r requirements.txt
```

3. **Configure Environment Variables:**

Copy the `env.example` file to a new file named `.env`, and fill in the values:

```plaintext
LLM_BASE_URL=<openai-compatible-endpoint, e.g. http://127.0.0.1:4000/v1>
LLM_API_KEY=<your-api-key>
LLM_MODEL=<model-name, e.g. gpt-6.2-sol>
RSS_URL=<science-journal-rss-feed-url>
WEBHOOK_URLS=<your-discord-webhook-urls,comma-separated>
HASH_FILE_PATH=./latest_entry_hash.txt
```

Ensure you replace `<placeholder>` with your actual data. `LLM_BASE_URL`, `LLM_API_KEY` and `LLM_MODEL` are required; the script stops at start-up if any of them is missing. To use another model (GPT, Claude, Gemini, ...), change only `LLM_MODEL`.

## Usage

Execute the script to fetch the latest articles, summarize them in Japanese, and post to Discord:

```bash
python science.py
```

### Cron Job

For automatic daily updates, consider adding a cron job:

```bash
0 9 * * 5 /path/to/your/venv/python /path/to/science.py
```

This example runs the script every Friday at 9:00 AM.

## How It Works

1. **Fetch Articles:** Uses RSS to get the latest articles from *Science*.
2. **Retrieve Abstracts:** Looks up articles by DOI in Crossref to get abstracts, and falls back to PubMed when Crossref has none.
3. **Summarize with AI:** Sends each abstract to the configured model to generate a concise Japanese summary. Articles with no abstract get `要約なし` without calling the model.
4. **Post to Discord:** Formats the summaries and posts them to a Discord channel.

### Note

- The script respects API rate limits by including pauses between requests. Adjust these as necessary based on your API usage policies.
- If no new articles are found, the script will skip processing.
- All summaries are generated before anything is posted. If the LLM call fails (endpoint down, timeout, error, or an empty reply), the script exits with status 1 without posting and without saving the hash, so it can simply be rerun.
- Discord posting: each post gets up to 5 attempts in total. A 429 waits for the delay Discord asks for (at most 60 s); 5xx and network errors wait 1, 2, 4 and 8 s. Any other status (e.g. a redirect, 400, or 404 for a deleted webhook) stops at once. If a post still fails, the script stops there, exits with status 1 and does not save the hash. Each successful post is recorded in `<state file>.posted.json` (webhooks are stored as a short hash, never the URL), so rerunning the script skips the recorded posts and posts only what is left. A post can still be duplicated in a rare case: Discord accepted it but the reply was lost (timeout) or the script stopped before recording it. If the record file cannot be read, the script stops without posting; check it, or delete it to post everything again. The record is deleted once the hash is saved.
- If multiple Discord Webhook URLs are set, messages will be posted to all of them.

## Contributing

Contributions to improve the script or documentation are welcome. Please follow the standard GitHub pull request process to propose changes.
