# 02_regeocode-nominatim.py — country-restricted re-geocoding of rows flagged by 12b.
# Usage: SSL_CERT_FILE=<CA bundle if behind a proxy> python3 02_regeocode-nominatim.py to_geocode.csv nominatim_results.csv
# to_geocode.csv is written by 01_geocode-country-check.R; results are validated by 03_regeocode-validate.R.
# Country-restricted re-geocoding with Nominatim (usage policy: <= 1 request/s, identifying User-Agent).
import csv, json, sys, time, urllib.parse, urllib.request
inp, out = sys.argv[1], sys.argv[2]
import os
UA = os.environ["NOMINATIM_USER_AGENT"]
def q(params):
    url = "https://nominatim.openstreetmap.org/search?" + urllib.parse.urlencode({**params, "format": "jsonv2", "limit": 3, "addressdetails": 0})
    for k in range(3):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": UA}), timeout=30) as r:
                time.sleep(1.1); return json.loads(r.read().decode())
        except Exception as e:
            time.sleep(5 * (k + 1))
    return []
rows = list(csv.DictReader(open(inp, encoding="utf-8")))
with open(out, "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f); w.writerow(["fid", "query", "rank", "lat", "lon", "display_name", "class", "type", "addresstype", "importance"])
    for i, r in enumerate(rows):
        tries = []
        if r["iso2"]: tries.append(({"q": r["loc_clean"], "countrycodes": r["iso2"].lower()}, "loc|cc"))
        tries.append(({"q": f'{r["loc_clean"]}, {r["Country"]}'}, "loc,country"))
        got = False
        for params, lab in tries:
            res = q(params)
            for k, h in enumerate(res):
                w.writerow([r["fid"], lab, k + 1, h.get("lat"), h.get("lon"), h.get("display_name"), h.get("category", h.get("class")), h.get("type"), h.get("addresstype"), h.get("importance")])
            if res: got = True; break
        if not got: w.writerow([r["fid"], "none", 0, "", "", "", "", "", "", ""])
        if i % 50 == 0: print(i, flush=True); f.flush()
print("done", flush=True)
