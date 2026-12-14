import json
import urllib.request

url = "https://data.rcsb.org/rest/v1/core/entry/7ZM5"
req = urllib.request.Request(url, headers={"User-Agent": "atom-v4/0.1"})
with urllib.request.urlopen(req, timeout=30) as resp:
    payload = json.loads(resp.read().decode())
print(payload.get("struct", {}).get("title"))
print((payload.get("rcsb_accession_info") or {}).get("initial_release_date"))
