# Two fixed adjacent signs, with sharp maximum fold depth two

For a wheel-admissible width-thirteen half-gap tape with pinned four-gram record, compare entries 7 and 8 by strict less-than **in row 1 and in row 2**, with the raw tape at row 0. These two fixed bits determine the first failure depth. The upper bound requires only wheels 3,5,7, allowing separate starts. One comparison cannot work even if it can be chosen in advance from *any* row and reports ties separately. No bank only in rows 0 and 1 works even with the record and even if every sign is read. This is the fixed, clean, adjacent-only counterpart of [Fermat’s record-chosen fault budgets](https://github.com/eliottcassidy2000/math/blob/7955d87e54c8dcf3ddebe9cad34d36644bc95089/research/fermat-gilbreath-width-thirteen-sharp-fold-depth-under-noisy-comparisons.md) and the [raw nonadjacent two-bit budget](https://github.com/eliottcassidy2000/math/blob/27112dba58a6e9db1963f188851145819308ca96/research/gilbreath-fourgram-sharp-fixed-two-comparison-bits.md).

The first-hit coarsening and literal safe-prefix audit leaves 38 patterns through 7. In each pattern there is at most one unfixed interior label x and possibly one unfixed final slot. Neither chosen sign can see that final slot. Each underlying signed comparison through row 2 is piecewise affine in x. Each branch arises from at most eight signed occurrences of original gaps, so all affine constant terms have magnitude at most eight times the largest fixed gap. Each nonzero slope is an integer, so all finite breakpoints are within this bound. Checking the next integer therefore checks the entire upper ray. It always separates. For smaller x where both bits agree, the exact wheel or final-row inversion rejects each possibility. No gap-height cap is assumed.

The wheel cutoff for these two named bits is sharp: (1,2,4,8,16,2,4,8,15,16,2,4,8) and (1,2,4,8,15,16,2,4,8,16,2,4,8) have the same record and agree on both bits but fail at depths 6 and 4. They have common starts mod 3 and 5 and each fills the mod-7 wheel. For the independent lower bounds, the four all-prime common-wheel records in the replay have no single shared separating address anywhere in their 78-cell sign triangles. The first of those records already has identical signs at every address in both rows 0 and 1.

```js
function perm(a){return a.length?a.flatMap((v,i)=>perm(a.filter((_,j)=>j!==i)).map(p=>[v,...p])):[[]];}
function ad(A,B,n,p,x0,joint=true){
 const x=Array(n).fill(-1), all=(1<<p)-1;for(let j=0;j<x0.length;j++){let t=A[j],z=x0[j]; if(x[t]!==-1&&x[t]!==z)return false; x[t]=z;}
 function mask(a){let s=0,m=1;for(const g of a){s=(s+x[g])%p;m|=1<<s;}return m;}
 function walk(i){if(i===n){let a=mask(A),b=mask(B);return joint?(a|b)!==all:a!==all&&b!==all;}
 if(x[i]>=0)return walk(i+1);for(let a=0;a<p;a++){x[i]=a;if(walk(i+1))return true;}x[i]=-1;return false;}
 return walk(0);
}

function ex(a){
 a=a.slice();const tail=[];
 for(let n=a.length;n>0;n--){tail.push(a[n-1]);for(let j=0;j<n-1;j++)a[j]=Math.abs(a[j]-a[j+1]);}
 let x=new Set([1]);
 for(const b of tail.reverse()){const y=new Set;for(const v of x){y.add(b+v);if(b>=v)y.add(b-v);}x=y;}
 return [...x].filter(z=>z>0);
}
function fast(){const W=13,K=4,I=[...Array(W).keys()],H=I.slice(4,9),out=new Map();for(const hp of perm(H)){const B=I.slice();H.forEach((j,i)=>B[j]=hp[i]);const D=I.slice(0,10).filter(i=>I.slice(i,i+4).some(j=>B[j]!==j));if(!D.length)continue;const pop=(i,amt,P)=>{if(i===D.length){const m=new Map(),A=P.map(x=>{if(!m.has(x))m.set(x,m.size);return m.get(x)}),C=B.map(x=>A[x]);if(!A.every((x,j)=>x===C[j]))out.set(A.join(',')+'|'+C.join(','),[A,C,m.size]);return;}for(let j=0;j<D.length;j++)if(!(amt>>j&1)){let Q=P.slice(),ok=true;for(let z=0;z<K;z++){let x=Q[D[i]+z],y=Q[B[D[j]+z]];if(x===y)continue;if(x<y)[x,y]=[y,x];if(x<4){ok=false;break;}for(let a=0;a<W;a++)if(Q[a]===x)Q[a]=y;}if(ok)pop(i+1,amt|(1<<j),Q);}};pop(0,0,I);}return [...out.values()];}

const merged=new Map();for(const [a,b,m] of fast()){
 const q=[0,1,2,3];function go(i,M){if(i===m){const A=a.map(x=>q[x]),B=b.map(x=>q[x]);if(!A.every((x,i)=>x===B[i]))merged.set(A.join(',')+'|'+B.join(','),[A,B,M+1]);return;}for(let x=0;x<=M+1;x++){q[i]=x;go(i+1,Math.max(x,M));}}go(4,3);
}
const Z=[6,8].map(v=>[v,[...merged.values()].filter(q=>[3,5].every(p=>ad(...q,p,[1,2,4,v].map(t=>t%p),false)))]);
const keep=new Map();function pref(a,n){if(a.length===n)return[a];return ex(a).flatMap(x=>pref([...a,x],n));}
for(const [v,L] of Z)for(const [a,b,m] of L){const d=a.findIndex((x,i)=>x!==b[i]);for(const p of pref([1,2,4,v],d+1)){let val=Array(m).fill(null),seen=new Map,ok=true;for(let i=0;i<p.length;i++){const id=a[i],w=p[i];if(val[id]!==null&&val[id]!==w||seen.has(w)&&seen.get(w)!==id){ok=false;break;}val[id]=w;seen.set(w,id);}if(!ok)continue;
 if([3,5,7].every(pr=>ad(a,b,m,pr,p.map(w=>w%pr),false)))keep.set(a.join(',')+'|'+b.join(',')+'|'+val,[a,b,val,d]);
 }}const sig=w=>w.slice(3).map((_,i)=>w.slice(i,i+4).join(',')).sort().join('|');
if(merged.size!==8999||keep.size!==38)throw Error('class counts');
for(const [a,b,V] of keep.values()){
 const S=sig(a),out=new Set();
 for(const q of perm(a.slice(4,9))){
  const w=[...a.slice(0,4),...q,...a.slice(9)];
  if(sig(w)===S)out.add(w.join(','));
 }
 if(out.size!==2)throw Error('fiber');
 const bank=[[4,9],[5,9],[7,5]].map(([i,j])=>[i-1,j-1]);
 for(const order of perm(V.map((_,i)=>i))){
  const val=order.filter(i=>V[i]!=null).map(i=>V[i]);
  if(val.some((x,i)=>i>0&&val[i-1]>x))continue;
  const r=V.map((_,i)=>order.indexOf(i));
  if(!bank.some(([i,j])=>(r[a[i]]<r[a[j]])!==(r[b[i]]<r[b[j]])))throw Error('fixed three');
 }
}

const K=[...keep.values()];const bad=[];
const dep=w=>{let j=0;while(w.length&&w[0]===1){w=w.slice(1).map((v,i)=>Math.abs(v-w[i]));j++;}return j;};
const D=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
const read=a=>{const x=D(a.slice(0,12)), y=D(x);return [x[6]<x[7],y[6]<y[7]].join();};
for(const [a,b,V] of K){
const v=V.slice(), T=a.at(-1);
const f=V.map((x,i)=>x===null&&a.slice(0,12).includes(i)?i:null).filter(x=>x!==null);
if(f.length>1)throw Error("more than one free interior");
const i=f[0], cap=8*Math.max(...V.filter(x=>x!==null));
for(let q=1;q<=(f.length?cap+1:1);q++){
 if(f.length){if(V.includes(q))continue;v[i]=q;}
 const xx=a.slice(0,12).map(i=>v[i]),yy=b.slice(0,12).map(i=>v[i]);
 if(read(xx)!==read(yy))continue;
 if(f.length&&q===cap+1)throw Error("unbounded bad sign");
 const tailFree=v[T]===null;
 const ord=()=>new Set(v.filter(x=>x!==null)).size===v.filter(x=>x!==null).length;
 const wheel=()=>[3,5,7].every(p=>{
 let live=false;const m=w=>{let x=0,h=1;for(let j of w){x=(x+v[j])%p;h|=1<<x;}return h;};
 const both=()=>m(a)!==(1<<p)-1&&m(b)!==(1<<p)-1;
 if(v[T]!=null)return both();for(let r=0;r<p;r++){v[T]=r;live||=both();}v[T]=null;return live;});
 const A=a.slice(0,-1).map(j=>v[j]),B=b.slice(0,-1).map(j=>v[j]),x=dep(A),y=dep(B);
 if(!tailFree){if(wheel()&&dep(a.map(j=>v[j]))!==dep(b.map(j=>v[j])))bad.push([a,b,v.slice()]);continue;}
 if(x!==y){if(wheel())bad.push([a,b,v.slice()]);continue;}
 if(x<12)continue;
 for(const t of new Set([...ex(A),...ex(B)])){v[T]=t;if(ord()&&wheel()&&dep([...A,t])!==dep([...B,t]))bad.push([a,b,v.slice()]);}v[T]=null;
 }
}

if(bad.length)throw Error('bad shallow comparison record');
const tests=[[[1,2,4,8,16,2,4,8,61,2,4,8,135],[1,2,4,8,61,2,4,8,16,2,4,8,135],6,4],[[1,2,4,8,10,8,10,8,19,8,10,8,6],[1,2,4,8,10,8,19,8,10,8,10,8,6],8,6],[[1,2,4,8,16,2,4,8,18,4,8,16,5],[1,2,4,8,18,4,8,16,2,4,8,16,5],6,4],[[1,2,4,8,6,6,6,70,8,6,6,70,3],[1,2,4,8,6,6,70,8,6,6,6,70,3],7,6]];
const signs=w=>{let a=w,s=[];while(a.length>1){for(let i=0;i<a.length-1;i++)s.push(Math.sign(a[i+1]-a[i]));a=D(a);}return s;};
let possible=new Set(Array.from({length:78},(_,i)=>i));
for(const [a,b,x,y] of tests){
 if(sig(a)!==sig(b)||a.slice(0,4).join()!==b.slice(0,4).join()||a.slice(-4).join()!==b.slice(-4).join()||dep(a)!==x||dep(b)!==y||x===y)throw Error('record');
 for(const p of [3,5,7,11,13,17,19,23]){
  const S=new Set([0]);for(const w of [a,b]){let z=0;for(const v of w){z=(z+v)%p;S.add(z);}}if(S.size===p)throw Error('wheel');
 }
 const u=signs(a),v=signs(b);possible=new Set([...possible].filter(i=>u[i]!==v[i]));
}
if(possible.size)throw Error('single address');
const u=signs(tests[0][0]),v=signs(tests[0][1]);
if(u.slice(0,23).join()!==v.slice(0,23).join())throw Error('minimum depth');
return [merged.size, keep.size, tests.length];
```
