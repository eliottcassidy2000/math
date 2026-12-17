#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
mkdir -p linked85
if [ ! -s linked85/input-07 ]; then split -n l/8 -d sharded-85.tsv linked85/input-; fi
pids=()
for k in {0..7}; do
 f=$(printf 'linked85/input-%02d' "$k")
 test -s "$f"
 if [ ! -s "$f.json" ]; then
   (node vetoReport.cjs "$f" > "$f.pending" && mv "$f.pending" "$f.json") 2>"$f.err" &
   pids+=("$!")
 fi
done
for p in "${pids[@]}"; do wait "$p"; done
node - <<'JS'
const fs=require('fs');
const by={};
for(let k=0;k<8;k++){
 const d=JSON.parse(fs.readFileSync('linked85/input-'+String(k).padStart(2,'0')+'.json','utf8'));
 for(const [i,a] of Object.entries(d)){
  const b=(by[i]??={dyad:0,advanced:0,veto:{},open:[]});
  b.dyad+=a.dyad;b.advanced+=a.advanced;b.open.push(...a.open);
  for(const [p,n] of Object.entries(a.veto))b.veto[p]=(b.veto[p]??0)+n;
 }
}
if(Object.values(by).reduce((n,x)=>n+x.dyad,0)!==2811319)throw Error('record count');
fs.writeFileSync('parallel-veto85.next',JSON.stringify(by));
fs.renameSync('parallel-veto85.next','parallel-veto85.json');
console.log(Object.fromEntries(Object.entries(by).map(([k,r])=>[k,[r.dyad,r.advanced,r.open.length]])));
JS
