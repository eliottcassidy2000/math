# One record-chosen bit suffices at sharp width thirteen

**Theorem (wheel model, no numerical gap cap).** Pin both four-gap ends of a length-13 positive half-gap word and retain its directed four-gram multiset. Among the words compatible with this record that pass the prime wheels, either all have the same first leading-one failure depth, or there are exactly two distinct words. In the latter case one binary question about a record-chosen comparison of two named gaps gives the depth. The two words may use separate wheel starts. A probe fixed before seeing the record does not suffice: [two incompatible records](https://github.com/eliottcassidy2000/math/blob/22941764a9ae2eebdcbfc4c055f83e8b8eea30f2/research/gilbreath-width-thirteen-no-universal-signed-gap-comparison.md).

## Exhaustion without a height bound

Use the [four-gram shape census](https://github.com/eliottcassidy2000/math/blob/9571c5c540814d028e2030307e8c0887d5bd149b/research/gilbreath-fourgram-sharp-all-prime-admissible-width-thirteen.md). A depth-changing pair has common first four gaps (1,2,4,6) or (1,2,4,8), by the first four rows and wheels 3 and 5. Its hidden multiset is fixed: each hidden position has multiplicity four in the aggregate of the four-grams, and the pinned positions' contributions are known. Permute the five hidden positions, cancel unchanged four-grams, and match the remaining four-grams; matching forces equality between named positions. Store a most-general equality template. Different symbols are *allowed* to take equal values. There are 505 templates for each of the two prefixes, including both orientations of each pair.

In a pair of different failure depths, orient A as the later failure and let j be the first differing gap. A must survive through the row using gap j: all earlier rows coincide between A and B. To handle specializations, take the first symbolic mismatch and either impose that it is the first real mismatch, or merge those two symbols and repeat. There are 533 templates with that refinement. For any proposed first mismatch, the finite safe extensions of A through that position are computed by inverting each absolute difference along the right edge, starting at 1. Allowing extra candidates (not requiring B to fail yet and not requiring all distinct symbol values) is harmless. The separate-start tests at 3,5,7,11,13,17,19 leave zero marked pairs with fourth gap 6 and twelve with fourth gap 8.

To add a distinct third word C, superimpose a second pair template (A,C) on the **same ordered A** from a surviving pair, before making any further modular choices. Every equality on the two copies of A must hold in the same integral word. Reject any conflict between pinned literals. If the merged template identifies two of A,B,C in all positions, no specialization gives a third distinct word. Every attempted join is rejected by one of these tests; no further wheel test for C is needed. The code contains the later wheel check as a sentinel, and the count reaching it is zero.

Finally the record determines the full multiset of gaps. If two compatible words have different gap orders but the same sign at every named pair, their weak orders would agree. The common multiset would then assign the same value to every position, contradicting distinctness. So choose a comparison whose sign differs and ask whether it has the first word's sign. This is one bit, not a three-valued read or a full gap value. It works without knowing the actual prime start. The theorem concerns the wheel model; it neither realizes any pair on consecutive primes nor controls the prime wall from 2.

## Exact replay
```js
function shapes(k,w,pre){
 const I=Array.from({length:w},(_,i)=>i),H=I.slice(k,w-k),S=new Map();
 const B=I.slice(),x=H.slice();
 function choose(h){
 if(h<x.length){for(let j=h;j<x.length;j++){[x[j],x[h]]=[x[h],x[j]];B[H[h]]=x[h];choose(h+1);[x[j],x[h]]=[x[h],x[j]];}return}
 const D=I.slice(0,w-k+1).filter(l=>B.slice(l,l+k).some((v,i)=>v!==l+i));if(!D.length)return;
 const R=I.slice(),Q=I.map(i=>i<pre.length?pre[i]:0),L=D.slice();
 const root=i=>{while(i!==R[i])i=R[i];return i;};
 function match(h){
  if(h===D.length){const M=new Map(),A=I.map(i=>{let v=root(i);if(!M.has(v))M.set(v,M.size);return M.get(v)}),C=B.map(i=>A[i]);if(A.some((v,i)=>v!==C[i]))S.set(A+"|"+C,[A,C,M.size]);return}
  for(let j=h;j<L.length;j++){
   [L[j],L[h]]=[L[h],L[j]];
   let undo=[],ok=true;for(let l=0;l<k;l++){let a=root(D[h]+l),b=root(B[L[h]+l]);if(a===b)continue;if(Q[a]&&Q[b]&&Q[a]!==Q[b]){ok=false;break}undo.push([a,b,Q[a]]);R[b]=a;Q[a]||=Q[b];}
   if(ok)match(h+1);for(let l=undo.length-1;l>=0;l--){let [a,b,q]=undo[l];R[b]=b;Q[a]=q;}
   [L[j],L[h]]=[L[h],L[j]];
  }
 }
 match(0)
 }choose(0);return [...S.values()];
}
function refine(S,p){
 const M=new Map();
 for(let [a,b] of S){
 for(;;){
 const k=new Map(),f=i=>{if(!k.has(i))k.set(i,k.size);return k.get(i)};
 a=a.map(f);b=b.map(f);let j=a.findIndex((x,i)=>x!==b[i]);if(j<0)break;
 if(p.some((x,l)=>p.some((y,m)=>x!==y&&a[l]===a[m])))break;
 M.set(a+"|"+b,[a,b,k.size]);
 let u=a[j],v=b[j];
 a=a.map(x=>x===v?u:x);b=b.map(x=>x===v?u:x);
 }}
 return [...M.values()];
}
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
function live(pref,S){
 const out=[];
 for(const [a,b,n] of S){const j=a.findIndex((v,i)=>v!==b[i]);
 let P=[pref];while(P.length&&P[0].length<=j)P=P.flatMap(q=>ex(q).map(x=>[...q,x]).filter(q=>{let V={};return q.every((x,i)=>V[a[i]]===undefined?(V[a[i]]=x,true):V[a[i]]===x)&&[3,5,7,11,13].every(p=>new Set(q.reduce((s,x)=>[...s,(s.at(-1)+x)%p],[0])).size<p)}));
 for(const q of P){if(![3,5,7,11,13,17,19].every(p=>ad(a,b,n,p,q.map(t=>t%p),false)))continue;
 const V=Array(n).fill(0);q.forEach((x,i)=>V[a[i]]=x);out.push([a,b,V,q,j]);}
 }return out;
}
function third(S,P){
 let tested=0;
 for(const [a,b,V] of P)for(const [e,c,m] of S){
  const n=V.length,R=Array.from({length:n+m},(_,i)=>i),x=[...V,...Array(m).fill(0)];
  const root=i=>{while(R[i]!==i)i=R[i];return i};let ok=true;
  for(let i=0;i<a.length;i++){
   const t=root(a[i]),u=root(n+e[i]);if(t===u)continue;
   if(x[t]&&x[u]&&x[t]!==x[u]){ok=false;break}
   R[u]=t;x[t]||=x[u];
  }
  if(!ok)continue;
  let A=a.map(root),B=b.map(root),C=c.map(i=>root(n+i));
  const key=i=>x[i]?"v"+x[i]:"r"+i;
  if(new Set([A,B,C].map(w=>w.map(key).join())).size<3)continue;
  tested++;
  const k=new Map;for(const i of [...A,...B,...C])if(!k.has(i))k.set(i,k.size);
  const F=[...k.keys()].map(i=>x[i]);[A,B,C]=[A,B,C].map(w=>w.map(i=>k.get(i)));
  const good=p=>{
   const z=F.map(v=>v?v%p:-1);
   function test(w){let t=0,m=1;for(const i of w){t=(t+z[i])%p;m|=1<<t;}return m!==(1<<p)-1;}
   function go(i){
    if(i===z.length)return [A,B,C].every(test);
    if(z[i]!==-1)return go(i+1);
    for(let j=0;j<p;j++){z[i]=j;if(go(i+1)){z[i]=-1;return true}}z[i]=-1;return false;
   }
   return go(0);
  };
  if([3,5,7,11,13,17,19].every(good))throw Error("residual triple");
 }
 return tested;
}
for(const last of [6,8]){
 const p=[1,2,4,last],S=shapes(4,13,p),R=refine(S,p),P=live(p,R);
 if(S.length!==505||R.length!==533||P.length!==(last===6?0:12))throw Error("shape census");
 console.log(p,third(S,P));
}

```
