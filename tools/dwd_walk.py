"""Diagnostics: walk the DWD open data tree under weather/nwp/v1 towards the ICON files (prints listings)."""
import re, urllib.request
UA={'User-Agent':'windsports.hu DWD ICON open-data reader'}
def ls(u):
    try:
        with urllib.request.urlopen(urllib.request.Request(u,headers=UA),timeout=60) as r: b=r.read().decode('utf-8','replace')
    except Exception as e: print('ERR',u,e); return None
    return [n for n in re.findall(r'href="([^"?]+)"',b) if not n.startswith('../') and not n.startswith('/')]
for model,var in (('icon-d2','U_10M'),('icon-eu','U_10M'),('icon-d2','VMAX_10M'),('icon-eu','T_2M')):
    u=f'https://opendata.dwd.de/weather/nwp/v1/m/{model}/p/{var}/r/'
    runs=ls(u) or []
    print(u,runs,flush=True)
    if not runs: continue
    u+=runs[-2]
    for _ in range(6):
        names=ls(u)
        if names is None: break
        print(u,len(names),names[:12],names[-3:],flush=True)
        dirs=[n for n in names if n.endswith('/')]
        if not dirs: break
        u+=dirs[0]
