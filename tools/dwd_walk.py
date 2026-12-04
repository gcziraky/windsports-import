"""Diagnostics: walk the DWD open data tree under weather/nwp/v1 towards the ICON files (prints listings)."""
import re, sys, urllib.request
UA={'User-Agent':'windsports.hu DWD ICON open-data reader'}
def ls(u):
    try:
        with urllib.request.urlopen(urllib.request.Request(u,headers=UA),timeout=60) as r: b=r.read().decode('utf-8','replace')
    except Exception as e: return None
    return [n for n in re.findall(r'href="([^"?]+)"',b) if not n.startswith('../') and not n.startswith('/')]
root='https://opendata.dwd.de/weather/nwp/v1/'
def walk(u,depth,want):
    names=ls(u)
    if names is None: print('ERR',u);return
    print(u,len(names),names[:25],flush=True)
    if depth==0: return
    dirs=[n for n in names if n.endswith('/')]
    pick=[d for d in dirs if re.search(want,d,re.I)] or dirs[:1]
    for d in pick[:3]: walk(u+d,depth-1,want)
walk(root,6,r'icon-?d2|icon-?eu|u_10m|10u|grib|^\d|latest|single|regular')
