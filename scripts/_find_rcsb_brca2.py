import json
import re
import urllib.request

UA = {"User-Agent": "Mozilla/5.0"}

for u in [
    "https://data.rcsb.org/rest/v1/core/entry/AF_AFP51587F5",
]:
    try:
        req = urllib.request.Request(u, headers=UA)
        txt = urllib.request.urlopen(req, timeout=30).read().decode("utf-8", "ignore")
        print("OK", u, len(txt))
        print(txt[:2000])
    except Exception as e:
        print("FAIL", u, e)

q = {
    "query": 'query { entry(entry_id:"AF_AFP51587F5") { rcsb_id struct { title } } }'
}
try:
    req = urllib.request.Request(
        "https://data.rcsb.org/graphql",
        data=json.dumps(q).encode(),
        headers={**UA, "Content-Type": "application/json"},
    )
    txt = urllib.request.urlopen(req, timeout=30).read().decode("utf-8", "ignore")
    print("GQL", txt[:1000])
except Exception as e:
    print("GQL FAIL", e)

html = urllib.request.urlopen(
    urllib.request.Request("https://www.rcsb.org/structure/AF_AFP51587F5", headers=UA),
    timeout=30,
).read().decode("utf-8", "ignore")
links = sorted(set(re.findall(r"https?://[^\s\"'<>]+", html)))
print("n links", len(links))
for L in links:
    if any(x in L.lower() for x in ("cif", "pdb", "model", "download", "alphafold")):
        print(L)
