// Exact residual-six B/C Pareto compiler, independent frozen signs.
// Usage: node residual-six-replay.js [start=0] [end=94].
// Requires Node.js with BigInt. Small /tmp / console output, no external inputs.
// See research/hadamard-erdos151-costed-boundary-relation-compiler-20261223.md.
const C=(a,k)=>{let o=[];function r(i,s){if(s.length===k){o.push(s);return}for(let j=i;j<=a.length-k+s.length;j++)r(j+1,[...s,a[j]])}r(0,[]);return o};
const V=[0,1,2,3,4,5], T=C(V,3), E=C(V,2), ei=new Map(E.map((e,i)=>[e.join(),i])),ti=new Map(T.map((e,i)=>[e.join(),i]));
function perm(a){if(!a.length)return [[]];return a.flatMap((x,i)=>perm(a.filter((_,j)=>j!==i)).map(p=>[x,...p]))}
const maps=perm(V).map(p=>T.map(t=>ti.get(t.map(i=>p[i]).sort((a,b)=>a-b).join())));
let left=new Set(C([...Array(20).keys()],6).map(c=>c.reduce((v,i)=>v|1<<i,0))),reps=[];
while(left.size){let z=left.values().next().value,bs=Array.from({length:20},(_,i)=>i).filter(i=>z>>i&1);for(let p of maps)left.delete(bs.reduce((s,i)=>s|1<<p[i],0));let O=T.filter((_,i)=>z>>i&1),r=V.map(v=>O.filter(t=>t.includes(v)).length),a=V.filter(v=>r[v]>=2);reps.push({m:z,O,r,a})}
if(reps.length!==94)throw Error("orbit count");
const relCache=new Map(),prefix=new Map();
function relations(ds,ri){let key=ri+":"+ds.join(","),old=relCache.get(key);if(old!==undefined)return old;let b=ds.reduce((s,d)=>s+d,0),lim=ri-b;if(!b){let v=ri>=6?[]:[{mask:1n,c:0}];relCache.set(key,v);return v}let known=ds.map((d,j)=>j),odd=known.filter(j=>ds[j]===1),opts=new Map();
for(let z=0;z<=lim;z++){let labels=[...known,...Array.from({length:z},(_,i)=>known.length+i)],edges=C(labels,2);for(let k=0;k<=lim;k++)for(let es of C(edges,k)){let deg=x=>es.filter(e=>e.includes(x)).length;if(odd.some(x=>deg(x)<1)||labels.slice(known.length).some(x=>deg(x)<2))continue;
for(let c=0;c<1<<k;c++){let mask=0n;for(let x=0;x<1<<labels.length;x++)if(es.every(([u,v],j)=>(x>>u&1)!=(c>>j&1)||(x>>v&1)!=(c>>j&1)))mask|=1n<<BigInt(x&((1<<known.length)-1));let v=opts.get(mask);if(v===undefined||k<v)opts.set(mask,k)}
}}
let O=[...opts].map(([mask,c])=>({mask,c})).sort((a,b)=>a.c-b.c||(a.mask<b.mask?-1:a.mask>b.mask?1:0)),min=[];for(let v of O)if(!min.some(u=>(u.mask&v.mask)===u.mask))min.push(v);relCache.set(key,min);return min}
for(let r=2;r<=6;r++){let set=new Set();function p(rem,ds,min){let o=relations(ds,r);if(o.length)for(let s=0;s<1<<ds.length;s++)set.add(ds.filter((_,i)=>s>>i&1).join(","));for(let v=min;v<=rem;v++)p(rem-v,[...ds,v],v)}p(r,[],1);prefix.set(r,set)}
function solve(rep){let {a,r,O}=rep,n=a.length,R=a.map(i=>r[i]),e=C([...Array(n).keys()],2),m=e.length;let internal=T.filter(t=>!O.some(o=>o.join()===t.join())).map(t=>C(t,2).map(x=>ei.get(x.join())));let proj=e.map(([i,j])=>ei.get([a[i],a[j]].join())),P=new Set();for(let x=0;x<1<<15;x++)if(internal.every(([i,j,k])=>!((x>>i&1)==(x>>j&1)&&(x>>j&1)==(x>>k&1))))P.add(proj.reduce((v,j,i)=>v|((x>>j&1)<<i),0));
let okPins=new Map();function ok(pin,ones){let k=pin+":"+ones;if(!okPins.has(k))okPins.set(k,[...P].some(x=>(x&pin)===ones));return okPins.get(k)}
let marks=[];for(let g=1;g<1<<m;g++){let es=e.filter((_,i)=>g>>i&1),d=Array(n).fill(0);es.forEach(([i,j])=>{d[i]++;d[j]++});if(d.every((v,i)=>v<=R[i]&&(!v||prefix.get(R[i]).has(String(v)))))marks.push({es,d,g})}
let Bpatterns=0,bankTuples=0,skips=0,bad=[],maxCross=0,nodes=0,covered=0;
let om=O.map(t=>t.reduce((v,i)=>v|(a.includes(i)?1<<a.indexOf(i):0),0));function hits(s){return om.every(m=>m&s)}
function process(ms){let inc=Array.from({length:n},(_,i)=>ms.flatMap((g,k)=>g.d[i]?[{mark:k,d:g.d[i]}]:[])),op=inc.map((x,i)=>relations(x.map(y=>y.d),R[i]));if(op.some(x=>!x.length))return;Bpatterns++;
let b=inc.map(x=>x.reduce((s,y)=>s+y.d,0)),potential=op.reduce((s,x,i)=>s|(x.some(v=>v.c+b[i]===R[i])?1<<i:0),0);if(!hits(potential)){skips++;return}
let ix=new Map(),key=(u,v)=>{let k=u+":"+v;if(!ix.has(k))ix.set(k,ix.size);return ix.get(k)},B=ms.flatMap((g,j)=>g.es.map(([u,v])=>[key(u,j),key(v,j),e.findIndex(x=>x[0]===u&&x[1]===v)])),X=inc.map((ar,u)=>ar.map(j=>key(u,j.mark))),patterns=[];
maxCross=Math.max(maxCross,ix.size);
for(let x=0;x<1<<ix.size;x++){let pin=0,ones=0,valid=true;for(let [u,v,j]of B){let a=x>>u&1,b=x>>v&1;if(a!==b)continue;let k=1<<j,c=1-a;if(pin&k&&((ones>>j&1)!==c)){valid=false;break}pin|=k;if(c)ones|=k}if(valid&&ok(pin,ones))patterns.push(X.map(ar=>1n<<BigInt(ar.reduce((v,j,i)=>v|((x>>j&1)<<i),0))))}
let full=(1n<<BigInt(patterns.length))-1n,opmask=op.map((rs,i)=>rs.map(r=>({...r,pm:patterns.reduce((v,p,j)=>v|((p[i]&r.mask)?1n<<BigInt(j):0n),0n)}))),suffix=Array(n+1);suffix[n]=full;for(let i=n-1;i>=0;i--)suffix[i]=suffix[i+1]&opmask[i].reduce((v,r)=>v&r.pm,full);
function rec(i,mask,choices,sat){if(!hits(sat|(potential&~((1<<i)-1))))return;if(mask&suffix[i]){covered++;return}if(i===n){bankTuples++;if(!mask&&bad.length<10)bad.push({ms:ms.map(x=>x.g),choices:choices.map(x=>[x.mask.toString(),x.c])});return}
for(let M of opmask[i])rec(i+1,mask&M.pm,[...choices,M],sat|(b[i]+M.c===R[i]?1<<i:0))}rec(0,full,[],0)}
function dfs(start,ms,ds){nodes++;process(ms);for(let i=start;i<marks.length;i++){let g=marks[i],dd=ds.map((b,j)=>g.d[j]?[...b,g.d[j]].sort((a,b)=>a-b):b);if(dd.every((v,j)=>prefix.get(R[j]).has(v.join(","))))dfs(i,[...ms,g],dd)}}
dfs(0,[],Array.from({length:n},()=>[]));return {m:rep.m,R,Bpatterns,bankTuples,covered,skips,bad,maxCross,nodes}}
const lo=Number(process.argv[2]??0),hi=Number(process.argv[3]??reps.length);
for(let i=lo;i<hi;i++){let x=solve(reps[i]);console.log(JSON.stringify({i,...x}));}
