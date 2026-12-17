# Sharp fixed signed-comparison budget at thirteen half-gaps: two bits

For the wheel-admissible pinned four-gram problem, the two fixed strict bits **a₄<a₈** and **a₅<a₉** determine first-failure depth. Indices start at one; ties read false. [Hadamard's two records](https://github.com/eliottcassidy2000/math/blob/22941764a9ae2eebdcbfc4c055f83e8b8eea30f2/research/gilbreath-width-thirteen-no-universal-signed-gap-comparison.md) show that even one three-outcome fixed comparison cannot suffice. This closes the [two-to-three bracket](https://github.com/eliottcassidy2000/math/blob/a718387ce103ab3438f9fa99abaab6d003eb49ab/research/gilbreath-fourgram-one-record-chosen-comparison-and-fixed-three.md). The one-read record-dependent solution also preserves a fixed site: on all 36 depth-critical prefix patterns, a[8] and b[8] are distinct formal labels, so one bit at slot 9 asks whether its value exceeds the smaller of the record's two candidates. Compare [Lagrange's exact gap-nine read](https://github.com/eliottcassidy2000/math/blob/e6fa798d450d25f3fe0f0816e551c183e2e8936b/research/gilbreath-fourgram-gap-nine-and-arbitrary-modulus-blindness.md). No consecutive-prime realization is required or claimed.

## Finite reduction without a height cap

Carry over the enumeration of 36 live literal-prefix patterns, retaining independent possible starts for the two candidates at each prime. The only potentially bad relative orders of the letter values are those where both signed comparison bits agree. In each such order there is exactly one unassigned label that can occur before the final slot (or exactly one unassigned label in total when the final label also occurs earlier). An already fixed label lies above it, so enumerate its finite integer interval. The only possible remaining free label is unique to the common final slot.

If the two prefixes before that slot have differing first-failure depths, one checks whether any tail residue is feasible independently at each prime. Any such feasibility would be enough to keep the candidate, so discarding failure here is safe; no such candidate survives. Equal failed depths cannot be changed by an appended letter. If both prefixes are still live at the final slot, one of the two next leading entries must remain equal to one for their depths to differ. Inverting the right-edge reflections gives a finite complete list of tails; replay rejects them all. This converts the spurious unrestricted order types into arithmetic constraints only where the two-bit bank actually needs them.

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
 if([3,5,7,11,13,17,19,23].every(pr=>ad(a,b,m,pr,p.map(w=>w%pr),false)))keep.set(a.join(',')+'|'+b.join(',')+'|'+val,[a,b,val,d]);
 }}const sig=w=>w.slice(3).map((_,i)=>w.slice(i,i+4).join(',')).sort().join('|');
if(merged.size!==8999||keep.size!==36)throw Error('class counts');
for(const [a,b,V] of keep.values()){
 const S=sig(a),out=new Set();
 for(const q of perm(a.slice(4,9))){
  const w=[...a.slice(0,4),...q,...a.slice(9)];
  if(sig(w)===S)out.add(w.join(','));
 }
 if(out.size!==2||a[8]===b[8])throw Error('fiber or ninth address');
 const bank=[[4,9],[5,9],[7,5]].map(([i,j])=>[i-1,j-1]);
 for(const order of perm(V.map((_,i)=>i))){
  const val=order.filter(i=>V[i]!=null).map(i=>V[i]);
  if(val.some((x,i)=>i>0&&val[i-1]>x))continue;
  const r=V.map((_,i)=>order.indexOf(i));
  if(!bank.some(([i,j])=>(r[a[i]]<r[a[j]])!==(r[b[i]]<r[b[j]])))throw Error('fixed three');
 }
}
const K=[...keep.values()];
const bank=[[4,8],[5,9]].map(([a,b])=>[a-1,b-1]), bad=[];
const d=w=>{let j=0;while(w.length&&w[0]===1){w=w.slice(1).map((v,i)=>Math.abs(v-w[i]));j++;}return j;};
for(const [a,b,V] of K)for(const o of perm(V.map((_,i)=>i))){const ff=o.filter(i=>V[i]!=null).map(i=>V[i]);if(ff.some((x,i)=>i&&ff[i-1]>x))continue;const s=(w,i,j)=>o.indexOf(w[i])<o.indexOf(w[j]);if(!bank.every(([i,j])=>s(a,i,j)===s(b,i,j)))continue;
const v=V.slice(), T=a.at(-1), free=V.map((_,i)=>i).filter(i=>v[i]==null);
 const tailFree=free.includes(T)&&!a.slice(0,-1).includes(T);
 const bounded=free.filter(i=>!tailFree||i!==T); if(bounded.length!==1)throw Error('unexpected free-label layout');for(const i of bounded){let j=o.indexOf(i), U=o.slice(j+1).map(l=>V[l]).find(x=>x!=null);if(U==null)throw Error("unbounded non-tail");for(let q=1;q<U;q++){
 if(V.includes(q))continue;v[i]=q; 
 const ord=()=>{const t=o.filter(j=>v[j]!=null).map(j=>v[j]);return t.every((x,i)=>!i||t[i-1]<x);};if(!ord())continue;
 const wheel=()=>[3,5,7,11,13,17,19,23].every(p=>{
 let live=false;const m=w=>{let x=0,h=1;for(let j of w){x=(x+v[j])%p;h|=1<<x;}return h;};
 const both=()=>m(a)!==(1<<p)-1&&m(b)!==(1<<p)-1;
 if(v[T]!=null)return both();for(let r=0;r<p;r++){v[T]=r;live||=both();}v[T]=null;return live;});
 const A=a.slice(0,-1).map(j=>v[j]),B=b.slice(0,-1).map(j=>v[j]),x=d(A),y=d(B);
 if(!tailFree){if(wheel()&&d(a.map(j=>v[j]))!==d(b.map(j=>v[j])))bad.push([a,b,v.slice()]);continue;}
 if(x!==y){if(wheel())bad.push([a,b,v.slice()]);continue;}
 if(x<12)continue;
 for(const t of new Set([...ex(A),...ex(B)])){v[T]=t;if(ord()&&wheel()&&d([...A,t])!==d([...B,t]))bad.push([a,b,v.slice()]);}v[T]=null;
 }v[i]=null;}
}

if(bad.length)throw Error('two-bank counterexample');return [merged.size,keep.size];
```
