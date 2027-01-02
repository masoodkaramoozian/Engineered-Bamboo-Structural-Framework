import numpy as np, json, sys
from PIL import Image
a = np.array(Image.open(sys.argv[1]).convert('RGB')).astype(int); raw = json.load(open(sys.argv[2]))
Y0, Y32 = 1052.0, 763.0; val = lambda y: (Y0 - y) * 32 / (Y0 - Y32); dk = (a.max(2) < 170)
for k in raw:
    for r in raw[k]:
        xc = (r['x0'] + r['x1']) // 2
        cnt = np.array([dk[y, xc-7:xc+8].sum() for y in range(765, 1049)])
        rows = [765 + j for j, c in enumerate(cnt) if c >= 5 and not (xc > 860 and 765 + j < 830)]
        cl = []
        for y in rows:
            if cl and y - cl[-1][-1] <= 1: cl[-1].append(y)
            else: cl.append([y])
        r['caps_val'] = [float(val(np.mean(c))) for c in cl]
json.dump(raw, open(sys.argv[2], 'w'), indent=1)
