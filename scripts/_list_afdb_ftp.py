import re
import urllib.request

u = "https://ftp.ebi.ac.uk/pub/databases/alphafold/latest/"
html = urllib.request.urlopen(
    urllib.request.Request(u, headers={"User-Agent": "Mozilla/5.0"}), timeout=120
).read().decode("utf-8", "ignore")
hrefs = re.findall(r'href="([^"]+)"', html)
print("n files", len(hrefs))
for h in hrefs:
    if h.endswith("/") or h.startswith("?"):
        continue
    print(h)
