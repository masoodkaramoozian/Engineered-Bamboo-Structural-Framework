import numpy as np, json, sys
from PIL import Image
a = np.array(Image.open(sys.argv[1]).convert('RGB')).astype(int)
red = (a[:,:,0] > 170) & (a[:,:,1] < 110) & (a[:,:,2] < 110)
Y090, Y060 = 128.0, 258.0           # tick rows (0.90, 0.60 g/cm3)
val = lambda y: 0.90 - (y - Y090) * 0.30 / (Y060 - Y090)
names = ["L1","L2","L3","L4","L5","L6","L7","LZ"]; xc0 = [158.4,189.7,220.1,251.0,282.0,313.0,344.0,374.6]
# x centres: fit from spacing
out = []
for nm, xc in zip(names, xc0):
    x0 = int(round(xc)); win = red[40:270, x0-5:x0+6]
    w = win.sum(1); rows = np.where(w >= 1)[0] + 40
    wide = np.where(w >= 4)[0] + 40
    # contiguous blocks of wide rows
    blocks = []; s = wide[0]; p = wide[0]
    for y in wide[1:]:
        if y - p > 1: blocks.append((s, p)); s = y
        p = y
    blocks.append((s, p))
    mk = max(blocks, key=lambda t: t[1]-t[0])
    cy = (mk[0] + mk[1]) / 2.0
    caps = [b for b in blocks if b != mk and b[1]-b[0] <= 2]
    top = min(rows); bot = max(rows)
    out.append(dict(sample=nm, x=x0, marker_rows=[int(mk[0]),int(mk[1])], y_centre_px=float(cy), density=float(val(cy)), cap_top_px=int(top), cap_bot_px=int(bot),
                    sd_up=float(val(top) - val(cy)), sd_dn=float(val(cy) - val(bot))))
    print(nm, mk, 'rho=%.3f' % val(cy), 'err +%.3f/-%.3f' % (val(top)-val(cy), val(cy)-val(bot)))
json.dump(out, open('fig4a_raw.json', 'w'), indent=1)
