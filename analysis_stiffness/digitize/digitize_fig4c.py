import numpy as np, json, sys
from PIL import Image
a = np.array(Image.open(sys.argv[1]).convert('RGB')).astype(int)
red = (a[:,:,0] > 200) & (a[:,:,1] < 60) & (a[:,:,2] < 60); dark = a.max(2) < 120
tick_y = np.array([284, 232, 181.5, 130, 78.0]); tick_v = np.array([0, 15, 30, 45, 60.0])
m, c = np.polyfit(tick_y, tick_v, 1); val = lambda y: m * y + c
fit_resid = float(np.max(np.abs(m * tick_y + c - tick_v)))
runs = [(638,662),(670,695),(703,729),(737,762),(770,795),(803,828),(836,861),(869,894)]; names = ["L1","L2","L3","L4","L5","L6","L7","LZ"]
printed = dict(zip(names[:7], [56.7,48.2,36.4,33.1,28.1,27.3,18.4]))
out = []
for nm, (x0, x1) in zip(names, runs):
    xc = (x0 + x1) // 2; tops = []
    for x in range(x0 + 2, x1 - 1):
        if abs(x - xc) <= 2: continue
        ys = np.where(red[40:284, x])[0] + 40; tops.append(ys.min())
    yt = float(np.median(tops)) - 0.5; v = float(val(yt))
    # error bar: dark pixels in centre column(s) above the bar top -> cap rows
    col = dark[40:284, xc-4:xc+5].sum(1); rows = np.where(col >= 6)[0] + 40
    caps = []
    for y in rows:
        if caps and y - caps[-1][-1] <= 1: caps[-1].append(y)
        else: caps.append([y])
    cm = [float(np.mean(t)) for t in caps]
    out.append(dict(sample=nm, bar_top_px=yt, value_pct=v, printed_in_fig4b=printed.get(nm), cap_vals=[float(val(t)) for t in cm]))
    print(nm, 'digitized %.2f' % v, 'printed', printed.get(nm), 'caps', [round(float(val(t)), 1) for t in cm])
json.dump(dict(rows=out, axis_fit_max_resid_pct=fit_resid), open('fig4c_raw.json', 'w'), indent=1); print('axis fit resid', fit_resid)
