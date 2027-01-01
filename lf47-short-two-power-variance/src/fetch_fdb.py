# Fetch the factordb factorisation of 2^k - 1 for k = 1..1024 (public data, generic client name).
# usage: python3 fetch_fdb.py OUTFILE   -> lines "k status factor1^e1 factor2^e2 ..."
import json, sys, time, urllib.request
out = open(sys.argv[1], 'a')
done = set()
try:
    for l in open(sys.argv[1]): done.add(int(l.split()[0]))
except Exception: pass
for k in range(1, 1025):
    if k in done: continue
    for attempt in range(5):
        try:
            req = urllib.request.Request("http://factordb.com/api?query=2%%5E%d-1" % k, headers={"User-Agent": "factor-table-client"})
            d = json.load(urllib.request.urlopen(req, timeout=30))
            break
        except Exception as e:
            time.sleep(5 + 10 * attempt); d = None
    if d is None: print(k, "ERR", file=out, flush=True); continue
    print(k, d.get("status"), " ".join("%s^%d" % (f, e) for f, e in d.get("factors", [])), file=out, flush=True)
    time.sleep(0.7)
