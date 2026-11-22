// Spot list for the importers, read from the live site: node tools/spots.mjs <site> > spots.json
// spotsKey must match src/forecast.mjs of the site ('wind-valid-v2|id@lat,lon|...').
const site=process.argv[2]||'https://windsports.hu';
const r=await fetch(site+'/api/spots',{headers:{'User-Agent':'windsports-import'}});
if(!r.ok)throw Error('spot list: HTTP '+r.status);
const spots=(await r.json()).map(({id,lat,lon})=>({id,lat,lon}));
if(!spots.length)throw Error('spot list: empty');
process.stdout.write(JSON.stringify({spots,spotsKey:'wind-valid-v2|'+spots.map(s=>s.id+'@'+s.lat+','+s.lon).join('|')}));
