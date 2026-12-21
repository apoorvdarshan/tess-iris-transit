"""Run `python -m controls.geometry` from the checkout after archive.py."""
import csv, io, json
from pathlib import Path
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers
from astropy.wcs import WCS
from scipy.interpolate import CubicSpline
from archive import INPUT, CACHE, HOME, fetch, strip

iers.conf.auto_download = False
output = Path(__file__).resolve().parent

def minor(name):
    return json.loads((INPUT/name).read_text())

def norm(a):
    return np.linalg.norm(a, axis=-1)

def peaks(z):
    d = z - np.median(z, axis=0)
    ix = d.reshape(len(z), -1).argmax(1)
    y, x = np.unravel_index(ix, z.shape[1:])
    return np.c_[x+45, y+2019], d[np.arange(len(z)), y, x]

# Find changing peaks before reading any positions. First six hours: derive
# a second template from training frames alone, masking the target columns.
frames, headers = [], []
assert CACHE.is_dir(), 'Run archive.py first'
with (INPUT/'iris.csv').open() as inventory:
    for row in csv.DictReader(inventory):
        header, raw = strip(row, snapshot=None)
        h = fits.Header.fromstring(header)
        assert [h[k] for k in 'CAMERA CCD DQUALITY NAXIS1 NAXIS2 BITPIX'.split()] == [1,1,0,2136,2078,32]
        assert [h[k] for k in 'SCIROWS SCIROWE BFROWS BFROWE SMROWS SMROWE VROWS VROWE'.split()] == [1,2048,2049,2058,2059,2068,2069,2078]
        assert [h[k] for k in 'SCCSA SCCED SCCSC SCCEC'.split()] == [45,2092,1069,1580]
        assert all(h[k+str(i)+'P'] == 1 for i in (1,2) for k in ('CRPIX','CRVAL','CDELT'))
        assert (h['RADESYS'], h['TIMESYS'], h['TIMEPIXR'], h['BJDREFI']) == ('ICRS','TDB',.5,2457000)
        assert int(row['start']) == 7*2880+2018*2136*4 and raw.shape == (60,2136)
        frames.append(raw[:,44:2092])
        headers.append(h)
z = np.stack(frames)
assert len(z) == 97
xy, dn = peaks(z[:,:40])
n = 36
train = z[:n,:40].copy()
train[:,:,1405-45:1407-45] = 0
early, _ = peaks(train)
bt = np.array([(h['TSTART']+h['TSTOP'])/2 for h in headers])
bc = np.array([h['BARYCORR'] for h in headers])
utc = Time(2457000+bt-bc, format='jd', scale='tdb').utc.jd
assert np.allclose(np.diff(utc)*86400, 600, atol=.01, rtol=0)

with (INPUT/'iris_peers.csv').open() as inventory:
    target, = (r for r in csv.DictReader(inventory) if r['tic'] == '27550937')
with fits.open(io.BytesIO(fetch(target['url'], target['sha']))) as tp:
    h, a = tp[1].header, tp[1].data
    assert tp[0].header['TICID'] == 27550937
    y, x = np.where(tp[2].data & 2)
    ap = [(v+1-h[i+'CRP5P'])*h[i+'CDL5P']+h[i+'CRV5P'] for i,v in zip('12',(x,y))]
    assert set(zip(*ap)) == {(i,j) for i in (1405,1406) for j in (1742,1743)}
    t0 = 2563.268
    sel = (abs(a['TIME']-t0)<.4) & (a['QUALITY']==0)
    t, corr = a['TIME'][sel], a['TIMECORR'][sel].astype(float)
tu = Time(2457000+t-corr, format='jd', scale='tdb').utc.jd
tc = np.interp(t0,t,tu)
dt = (utc[:,None]-tu)*86400
take = abs(dt)<300
fit = np.polyfit((utc[:n]-tc)*24,early,1)
extrap = (utc[:,None]-tc)*24*fit[0]+fit[1]

q = minor('column_2054.json')
epoch = float(q['summary']['obs-time'])
state = minor('horizons_9b2404ce8c8e.json')['result']
assert 'Target body name: TESS (spacecraft) (-95)' in state and 'Center body name: Earth (399)' in state
vec = state.split('$$SOE')[1].split('$$EOE')[0].strip().split(',')
assert abs(Time(float(vec[0]),format='jd',scale='tdb').utc.jd-epoch)*86400 < .002
np.testing.assert_allclose(np.fromstring(q['summary']['xobs'],sep=','),np.array(vec[2:8],float),atol=1e-8,rtol=0)
item, = q['data_second_pass']
assert item[0].startswith('7 Iris ')
sb = SkyCoord(item[1],item[2].replace(' ','d',1).replace("'",'m').replace('"','s'),unit=('hourangle','deg'))
s = minor('horizons.json')['result']
assert all(v in s for v in ('Target body name: 7 Iris', 'Center body name: TESS (spacecraft) (-95)', 'JDUT','R.A.___(ICRF)'))
ep = np.array([[float(v) for v in l.split(',') if v.strip()] for l in s.split('$$SOE')[1].split('$$EOE')[0].strip().splitlines()])
assert ep[0,0] < utc.min() < utc.max() < ep[-1,0] and ep[9,0] == epoch
sky = CubicSpline(ep[:,0],ep[:,1:3])
wcs = [WCS(h,naxis=2) for h in headers]
def project(rd):
    return np.array([w.all_world2pix([r],1,tolerance=1e-9)[0] for w,r in zip(wcs,rd,strict=True)])

p = project(sky(utc))
linear = project(np.column_stack([np.interp(utc,ep[:,0],ep[:,k]) for k in (1,2)]))
mask = p[:,1]<=2058.5
buf = mask & (p[:,1]>2048.5)
j = np.argmin(abs(utc-tc))
res = xy-p
err = norm(res)
test = mask & (np.arange(len(z))>=n)
ref = np.genfromtxt(HOME/'paper/series.csv',delimiter=',',skip_header=1,usecols=(2,3,4,5))
inferred = np.genfromtxt(INPUT/'iris_sweep_peaks.csv',delimiter=',',skip_header=1,usecols=4)
assert (mask.sum(), buf.sum(), test.sum()) == (64, 62, 28)
assert np.array_equal(xy, ref[:,2:]) and err[mask].max() < .70
assert norm(extrap-p)[test].max() < .165 and np.all(take.sum(1) == 5)
print('UTC T0',Time(tc,format='jd').isot,'cached epoch minus T0 (s)',(epoch-tc)*86400)
print('clean TPFs per FFI',np.unique(take.sum(1),return_counts=True),'max central mismatch (s)',abs(dt).min(1).max())
print('changed memberships vs initial SAP bins',np.sum(take != (abs((t-t0)-(utc[:,None]-epoch))<5/1440)))
print('SB-ident vs direct arcsec',sb.separation(SkyCoord(*sky(epoch),unit='deg')).arcsec)
print('nearest FFI UTC',Time(utc[j],format='jd').isot,'offset s',(utc[j]-tc)*86400,'peak',xy[j],'prediction',p[j])
print('T0 projected using nearest WCS',wcs[j].all_world2pix([sky(tc)],1)[0])
print('max px: spline vs linear',norm(p-linear).max(),'linear vs saved',norm(linear-ref[:,:2]).max())
print('omit SIP at nearest FFI: px error',norm(wcs[j].wcs_world2pix([sky(utc[j])],1)[0]-p[j]))
for key,delta in [('omit BARYCORR',bc),('TDB as UTC',2457000+bt-bc-utc),('half cadence',300/86400),('epoch approximation',epoch-tc)]:
    print(key,'max px change',norm(project(sky(utc+delta))-p).max())
print('on / buffer',mask.sum(),buf.sum(),'boundary rows',p[[1,2,63,64],1])
print('full strip vs saved identical peaks',np.sum((xy==ref[:,2:]).all(1)&mask),'mean dx dy',res[mask].mean(0))
print('radial px median / max',np.median(err[mask]),err[mask].max(),'linear max',norm(xy-linear)[mask].max())
print('saved inferred column max abs error',abs(inferred-linear[:,0])[mask].max())
print('fit px/h and T0',fit,'predicted T0 offset px',norm(fit[1]-wcs[j].all_world2pix([sky(tc)],1)[0]))
print('held out',test.sum(),'max px vs Horizons / measured',norm(extrap-p)[test].max(),norm(extrap-xy)[test].max())
print('post-edge max at row 2058',np.sum((~mask)&(xy[:,1]==2058)),'first 26 max |dx|',abs(res[64:90,0]).max())
hours = (utc-tc)*24
sep = abs(np.arange(45,2093)-1405.5)
for name,rows in [('buffer',slice(30,40)),('smear',slice(40,50)),('virtual',slice(50,60))]:
    values = np.median(z[:,rows],axis=1)
    v = values[:,sep<1].mean(1)-np.median(values[:,(sep>8)&(sep<22)],axis=1)
    print(name,'local core minus shoulders DN',v[abs(hours)<1.35].mean()-v[abs(hours)>3].mean())
with (output/'peaks.csv').open('w',newline='') as file:
    out = csv.writer(file, lineterminator="\n")
    out.writerow('frame utc peak_x peak_y delta_DN JPL_x JPL_y fit_x fit_y'.split())
    for i,u in enumerate(utc):
        out.writerow([i,Time(u,format='jd').isot,*xy[i],int(dn[i]),*np.round(p[i],5),*np.round(extrap[i],5)])
