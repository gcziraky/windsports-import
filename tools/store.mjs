// Stores importer output in one environment (used by the ECMWF, ICON and GeoSphere workflows).
//   node tools/store.mjs <deploy config> <dir>
// <dir>/*.json with a 'spots' object  → KV 'spots:<model>'                 (3 days)
// <dir>/*.map.bin + *.map.json        → R2 object <model>/<run>.bin (MAPS bucket) and
//                                       KV 'mapcat:<model>' + 'mapcat:<model>:<run>' (2 days);
//                                       the wide pack (region 'wide') under 'mapcat:<model>@wide'
// The map object is written before its catalog, so a catalog never points at a missing object.
import {readFileSync,readdirSync,existsSync} from 'node:fs';
const [config,dir]=process.argv.slice(2);
const cfg=JSON.parse(readFileSync(config,'utf8')),token=process.env.CLOUDFLARE_API_TOKEN;
const ns=cfg.metadata.bindings.find(b=>b.name==='CATALOG').namespace_id;
const bucket=cfg.metadata.bindings.find(b=>b.name==='MAPS')?.bucket_name;
const api='https://api.cloudflare.com/client/v4/accounts/'+cfg.account_id;
async function call(path,init){const r=await fetch(api+path,{...init,headers:{Authorization:'Bearer '+token,...init.headers}});const text=await r.text();let j;try{j=JSON.parse(text);}catch{j={success:r.ok};}if(!r.ok||j.success===false)throw Error(path.split('?')[0]+': HTTP '+r.status+' '+JSON.stringify(j.errors||text.slice(0,200)));return j;}
const kvPut=(key,body,ttl)=>call('/storage/kv/namespaces/'+ns+'/values/'+encodeURIComponent(key)+'?expiration_ttl='+ttl,{method:'PUT',headers:{'Content-Type':'text/plain'},body});
const files=existsSync(dir)?readdirSync(dir):[];let failed=0;
if(!files.length)console.log('Nincs új adat.');
for(const f of files.filter(f=>f.endsWith('.json')&&!f.endsWith('.map.json'))){
 try{const body=readFileSync(dir+'/'+f,'utf8'),pack=JSON.parse(body);if(!pack.spots)continue;
  await kvPut('spots:'+pack.model,body,259200);console.log('KV ok: spots:'+pack.model,pack.run,body.length,'byte,',Object.keys(pack.spots).length,'spot');}
 catch(e){failed++;console.error(f,e.message);}
}
for(const f of files.filter(f=>f.endsWith('.map.json'))){
 try{const cat=JSON.parse(readFileSync(dir+'/'+f,'utf8')),blob=readFileSync(dir+'/'+f.replace(/\.json$/,'.bin'));
  if(!bucket)throw Error('Nincs MAPS R2-kötés a '+config+' fájlban.');
  await call('/r2/buckets/'+bucket+'/objects/'+cat.object.split('/').map(encodeURIComponent).join('/'),{method:'PUT',headers:{'Content-Type':'application/octet-stream'},body:blob});
  const body=JSON.stringify({...cat,storedAt:new Date().toISOString()});
  // The wide pack of a model (kite spots abroad) has its own catalog key: mapcat:<model>@wide.
  const name=cat.model+(cat.region&&cat.region!=='hu'?'@'+cat.region:'');
  await kvPut('mapcat:'+name+':'+cat.run,body,172800);await kvPut('mapcat:'+name,body,172800);
  console.log('R2+KV ok: térkép',name,cat.run,blob.length,'byte');}
 catch(e){failed++;console.error(f,e.message);}
}
if(failed)process.exit(1);
