# Highlight image for Chaos (AIP): 8.0139 in x 6.2739 in at 300 dpi, saved as TIFF and JPEG.
import os, sys, csv
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, numpy as np
sys.path.insert(0, '.')
from common import Lam_c_bessel

F = '../figs/'
os.makedirs(F, exist_ok=True)
W, H, DPI = 8.0139, 6.2739, 300
plt.rcParams.update({'font.size': 11})

fig = plt.figure(figsize=(W, H), dpi=DPI)
ax = fig.add_axes([0.08, 0.58, 0.38, 0.34])
t = np.linspace(0, 6, 300)
for tau, col in [(0.05, '#d55e00'), (0.6, '#0072b2')]:
    ax.plot(t, 3*(1-np.exp(-t/tau)), color=col, lw=2, label=r'lag $\tau=%g$' % tau)
ax.set_title(r'Lagged input $\lambda(t)$'); ax.set_xlabel('time'); ax.legend(frameon=False)

ax2 = fig.add_axes([0.59, 0.58, 0.38, 0.34])
ts = np.linspace(0.05, 3, 60); L = [Lam_c_bessel(x) for x in ts]
ax2.plot(ts, L, color='k', lw=2); ax2.fill_between(ts, L, max(L)*1.05, color='#9ecae1', alpha=.6)
ax2.text(1.0, max(L)*0.95, 'tips', ha='center'); ax2.text(1.8, 2.3, 'tracks', ha='center')
ax2.set_title(r'Exact threshold $\Lambda_c=j^2_{2\tau-1,1}/(4\tau)$')
ax2.set_xlabel(r'lag $\tau$'); ax2.set_ylabel(r'critical shift $\Lambda_c$'); ax2.set_ylim(1.8, max(L)*1.05)

ax3 = fig.add_axes([0.08, 0.09, 0.89, 0.34])
rd = [r for r in list(csv.reader(open('../data/p3_edges.csv')))[1:] if len(r) == 4]
c = [float(r[0]) for r in rd]; a2 = [float(r[2]) for r in rd]; b3 = [float(r[3]) for r in rd]
ax3.fill_between(c, a2, b3, color='#9ecae1'); ax3.plot(c, a2, 'k', lw=1); ax3.plot(c, b3, 'k', lw=1)
ax3.set_title('Weak damping: a window of dangerous lags that closes')
ax3.set_xlabel('damping $c$'); ax3.set_ylabel(r'lag $\tau$')
for a in (ax, ax2, ax3): a.spines[['top', 'right']].set_visible(False)

# Render at 600 dpi, then resample to 2405 x 1883 pixels (8.0139 in x 6.2739 in at 300 dpi), RGB.
from PIL import Image
fig.savefig(F+'_highlight_tmp.png', dpi=2*DPI, facecolor='white')
im = Image.open(F+'_highlight_tmp.png').convert('RGB').resize((2405, 1883), Image.LANCZOS)
im.save(F+'highlight_image.tif', dpi=(DPI, DPI), compression='tiff_lzw')
im.save(F+'highlight_image.jpg', dpi=(DPI, DPI), quality=95)
os.remove(F+'_highlight_tmp.png')
