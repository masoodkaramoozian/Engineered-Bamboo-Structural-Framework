import numpy as np, json, sys
from PIL import Image
IMG = sys.argv[1]; a = np.array(Image.open(IMG).convert('RGB')).astype(int)
Y0, Y32 = 1052.0, 763.0     # tick rows for 0 and 32 GPa (detected)
val = lambda y: (Y0 - y) * 32.0 / (Y0 - Y32)
blue = (a[:,:,2] > 150) & (a[:,:,0] < 110) & (a[:,:,1] < 110)
red = (a[:,:,0] > 150) & (a[:,:,1] < 110) & (a[:,:,2] < 110)
dark = a.sum(2) < 250
out = {}
for name, m in (("B_QB", blue), ("B_HB", red)):
    H = np.zeros(a.shape[1], int)
    for x in range(601, 944):
        y = 1050
        while y > 765 and m[y, x]: y -= 1
        H[x] = 1050 - y
    # group contiguous columns with height > 15
    runs = []; x = 601
    while x < 944:
        if H[x] > 15:
            s = x
            while x < 944 and H[x] > 15: x += 1
            runs.append((s, x - 1))
        else: x += 1
    out[name] = []
    for (s, e) in runs:
        if e - s < 10: continue
        xs = [xx for xx in range(s + 2, e - 1) if abs(xx - (s + e) / 2) > 2.5]   # avoid error-bar line
        tops = np.array([1050 - H[xx] + 1 for xx in xs])   # first non-colour pixel row -> boundary at y+0.5
        ytop = float(np.median(tops)) - 0.5
        xc = int(round((s + e) / 2))
        col = dark[765:1051, xc - 1:xc + 2].any(1); ys = np.where(col)[0] + 765
        # contiguous dark from top cap to bottom cap; choose the run containing/above bar top
        ys = ys[ys < 1049]
        out[name].append(dict(x0=s, x1=e, xc=xc, y_top_px=ytop, value=val(ytop), errtop_y=int(ys.min()) if len(ys) else None, errbot_y=int(ys.max()) if len(ys) else None,
                              err_hi=val(ys.min()) if len(ys) else None, err_lo=val(ys.max()) if len(ys) else None, top_px_spread=float(tops.std())))
json.dump(out, open('fig5f_raw.json', 'w'), indent=1)
for k in out:
    print(k)
    for i, r in enumerate(out[k]): print(' ', i + 1, r['x0'], r['x1'], 'val %.2f' % r['value'], 'err [%.2f, %.2f]' % (r['err_lo'], r['err_hi']) if r['err_lo'] else '', 'spread %.2f' % r['top_px_spread'])
