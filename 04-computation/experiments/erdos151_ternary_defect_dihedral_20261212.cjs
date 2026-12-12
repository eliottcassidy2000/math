// Independent local-plane compatibility replay. See 05-knowledge/results/lagrange_erdos151_ternary_defect_dihedral_orbits_20261212.md.
const R=n=>Array.from({length:n},(_,i)=>i),P=[1,3,9,27],V=R(81).map(x=>P.map(p=>Math.floor(x/p)%3)),mod=x=>(x%3+3)%3,id=v=>v.reduce((s,x,i)=>s+mod(x)*P[i],0),add=V.map(x=>V.map(y=>id(x.map((v,i)=>v+y[i])))),neg=V.map(x=>id(x.map(v=>-v))),S=[1,3,4,9,10,27,30,37];
const trip=[];for(let a=0;a<8;a++)for(let b=a+1;b<8;b++)for(let c=b+1;c<8;c++)if([S[a],neg[S[a]]].some(x=>[S[b],neg[S[b]]].some(y=>[S[c],neg[S[c]]].includes(add[x][y]))))trip.push([a,b,c]);

const pc=x=>x?1+pc(x&(x-1)):0;
const patterns=[];
for(let A=0;A<512;A++)for(let B=0;B<512;B++){
 const ab=pc(A)+pc(B);if(ab>12)continue;let F=0,U=0,ok=true;
 for(let y=0;y<3&&ok;y++)for(let z=0;z<3;z++){
  let a=3;for(let x=0;x<3;x++){const u=A>>(3*x+y)&1,v=B>>(3*x+z)&1;if(u===v)a&=u?1:2;}
  if(!a){ok=false;break;}if(a===2)F|=1<<(3*y+z);if(a===3)U|=1<<(3*y+z);
 }
 if(ok&&ab+pc(F)<=12)for(let k=U;;k=(k-1)&U){
  if(ab+pc(F|k)<=12)patterns.push(A|(B<<9)|((F|k)<<18));if(!k)break;
 }
}
function e(x,y){const d=add[y][neg[x]],i=S.indexOf(d);if(i>=0)return i*81+x;const j=S.indexOf(neg[d]);return j<0?-1:j*81+y;}
const lineOf=Array(648),allLines=[];
for(let i=0;i<8;i++)for(let x=0;x<81;x++)if(!lineOf[i*81+x]){
 const ed=[x,add[x][S[i]],add[x][neg[S[i]]]].map(v=>81*i+v).sort((a,b)=>a-b);
 const a={idx:allLines.length,dir:i,ed};for(const b of ed)lineOf[b]=a;allLines.push(a);
}
const pMap=trip.flatMap((t,f)=>{
 const a=S[t[0]],b=S[t[1]],plane=R(9).map(i=>add[[0,a,neg[a]][i%3]][[0,b,neg[b]][i/3|0]]);
 const seen=new Set(),patch=[];
 for(let x=0;x<81;x++)if(!seen.has(x)){
  const Q=plane.map(v=>add[x][v]).sort((x,y)=>x-y);Q.forEach(v=>seen.add(v));
  const B=[];let rem=Q;
  while(rem.length){const a=rem[0],X=rem.filter(x=>e(a,x)<0);B.push(X);rem=rem.filter(x=>!X.includes(x));}
  if(B.length!==3||B.some(x=>x.length!==3))throw Error("not K333");
  const edges=[[0,1],[0,2],[1,2]].flatMap(([i,j])=>B[i].flatMap(a=>B[j].map(b=>e(a,b))));
  const lines=[...new Set(edges.map(i=>lineOf[i]))].sort((a,b)=>a.idx-b.idx);
  const maps=lines.map(l=>l.ed.map(e=>edges.indexOf(e)));
  if(lines.length!==9||maps.some(a=>a.some(i=>i<0)))throw Error("pure partition");
  patch.push({f,lines,maps,keys:new Map()});
 }
 return patch;
});
const cnt=Array(8).fill(0);for(const t of trip)for(const i of t)cnt[i]++;
const vars=new Map();for(const l of allLines)if(cnt[l.dir]===2)vars.set(l.idx,vars.size);
for(const f of pMap){
 f.share=f.lines.flatMap((l,i)=>vars.has(l.idx)?[i]:[]);f.vars=f.share.map(i=>vars.get(f.lines[i].idx));
 for(const p of patterns){
  const val=[],def=[];
  f.maps.forEach((a,i)=>{const s=a.reduce((z,j,k)=>z+((p>>j&1)<<k),0),w=pc(s),v=31-Math.clz32(w===1?s:s^7);
   if(w===2)def.push(i);val.push(v);});
  const key=def.join(","),v=f.share.reduce((n,i,j)=>n+val[i]*3**j,0);
  if(!f.keys.has(key))f.keys.set(key,new Set());f.keys.get(key).add(v);
 }
 for(const [k,v] of f.keys)f.keys.set(k,[...v]);
}
const digits=R(729).map(x=>R(6).map(j=>1<<(Math.floor(x/3**j)%3)));
let visits=0;
function solve(pins){
 const Fs=pMap.map(f=>{const k=f.lines.flatMap((l,i)=>pins.has(l.idx)?[i]:[]).join(",");return [f.vars,f.keys.get(k)??[]];});
 let nodes=0;
 function rec(X){
  nodes++;const n=Fs.length;let changed=true,best=null;
  while(changed){
   changed=false;best=null;
   for(let i=0;i<n;i++){const [vs,F]=Fs[i],U=Array(6).fill(0),cand=[];
    outer:for(const c of F){const a=digits[c];for(let j=0;j<6;j++)if(!(a[j]&X[vs[j]]))continue outer;
     cand.push(c);for(let j=0;j<6;j++)U[j]|=a[j];
    }
    if(!cand.length)return false;
    if(cand.length>1&&(!best||cand.length<best[1].length))best=[vs,cand];
    for(let j=0;j<6;j++){const t=vs[j];if(U[j]!==X[t]){X[t]=U[j];changed=true;}}
   }
  }
  if(!best)return true;
  for(const c of best[1]){const Y=X.slice();best[0].forEach((v,i)=>Y[v]=digits[c][i]);if(rec(Y))return true;}
  return false;
 }
 const result=rec(Array(vars.size).fill(7));visits+=nodes;return {result,nodes};
}
const stepSet=new Set(S.flatMap(x=>[x,neg[x]])), autom=[];
function cols(A=[]){
 if(A.length===4){
  const f=V.map(x=>x.reduce((s,v,j)=>add[s][[0,A[j],neg[A[j]]][v]],0));
  if(new Set(f).size===81&&S.every(s=>stepSet.has(f[s])))autom.push(f);
  return;
 }
 for(const x of stepSet)if(!A.includes(x)&&!A.includes(neg[x]))cols([...A,x]);
}
cols();

const tdir=x=>S.includes(x)?S.indexOf(x):S.indexOf(neg[x]);
const act=autom.flatMap(f=>R(81).map(t=>allLines.map(l=>{const v=l.ed[0]%81,i=tdir(f[S[l.dir]]);return lineOf[i*81+add[f[v]][t]].idx;})));
const sort=(a,b,c)=>{if(a>b)[a,b]=[b,a];if(b>c)[b,c]=[c,b];if(a>b)[a,b]=[b,a];return (a*216+b)*216+c;};
for(const k of [2,3]){
const hit=new Uint8Array(k===3?216**3:216**2),sz=Array(k).fill(0);let n=0,keys=[],yes=0,peak=0;
const mark=(i,j,k0)=>{const addr=(a,b,c)=>k===3?sort(a,b,c):Math.min(a,b)*216+Math.max(a,b);if(hit[addr(i,j,k0)])return;
 const orb=new Set();for(const f of act)orb.add(addr(f[i],f[j],f[k0]));for(const a of orb)hit[a]=1;
 const ss=k===3?[i,j,k0]:[i,j],q=solve(new Set(ss));if(q.result){yes++;keys.push(ss);}n++;peak=Math.max(peak,q.nodes);
 if(n%200===0)console.log({k,n,yes,peak,visits});};
for(let i=0;i<216;i++)for(let j=i+1;j<216;j++)if(k===2)mark(i,j,0);else for(let l=j+1;l<216;l++)mark(i,j,l);
const records=hit.reduce((a,b)=>a+b,0);
if(yes!==0||n!==(k===2?42:1460)||records!==(k===2?23220:1656360)||autom.length!==16)throw Error("unexpected defect census");
console.log({k,n,yes,keys,peak,visits,records,autom:autom.length});
}
