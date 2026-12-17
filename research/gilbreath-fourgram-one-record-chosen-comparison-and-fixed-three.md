# One record-chosen comparison decides first failure at sharp four-gram width

**Theorem (exact wheel model).** Let a positive integer half-gap tape of length thirteen be admissible at every prime, with both four-letter ends and its directed four-gram inventory reported. If more than one first-failure depth is consistent with the report, the report admits **exactly two tapes before any wheel check**. One bit, comparing two tape entries at addresses chosen from this record, distinguishes the depths. In the fixed-address model, three binary comparisons suffice: at one-based addresses (4,9), (5,9), and (7,5), each read is the strict less-than test. [Two records rule out one fixed address even with a tie outcome](https://github.com/eliottcassidy2000/math/blob/22941764a9ae2eebdcbfc4c055f83e8b8eea30f2/research/gilbreath-width-thirteen-no-universal-signed-gap-comparison.md); this does not settle whether two fixed bits suffice across all records. The record-chosen bound is sharp by [the width-thirteen witness](https://github.com/eliottcassidy2000/math/blob/9571c5c540814d028e2030307e8c0887d5bd149b/research/gilbreath-fourgram-sharp-all-prime-admissible-width-thirteen.md). This is not a claim that any witness appears as consecutive prime gaps.

## Why the search is exact and independent of alphabet size

A four-gram inventory, supplemented by the known final three letters, gives the letter multiset (take the first letter of each gram). Thus a mate permutes only slots 5 through 9. For each permutation cancel the literally unchanged four-gram windows. Match the remaining windows by a bijection and equate their four coordinates. This gives a finest equality relation for each matching. Enumerate *all coarsenings* keeping the first four marks distinct, since two unconstrained labels may have the same actual value. A depth disagreement requires a live common first four, so the inherited prime-wheel prefix argument gives (1,2,4,6) or (1,2,4,8). There are 8,999 ordered equality-pattern pairs after the merge of duplicates.

Let j be the first unequal tape position within a pair. Orient the pair toward the tape with later first failure. Its first j leading entries must stay equal to one: all earlier rows use the same prefix of both tapes, and the later failure cannot be at the first affected row. Enumerate its literal safe prefixes through j by inverting the right-edge reflections one row at a time, starting at one. This is exact for positive integral half-gaps. At every step a prescribed absolute difference y against known boundary h has only possible nonnegative antecedents h+y and h−y when nonnegative. No numerical bounds on unexposed letters are used. At each prime from 3 through 23 test feasibility of unexposed labels modulo the prime. The two starts may differ, and different primes may borrow different lifts. These relaxations can only keep spurious pairs, not remove any genuine one. Exactly 36 oriented literal-prefix patterns survive.

For each surviving pattern take the first formal word and permute its five hidden symbols again, now keeping that word's full gram record fixed without any wheel constraint. Exactly two distinct words survive in each of the 36 cases. Assigning the actual values to their distinct symbols proves the theorem for every numerical report, not just tested sizes. If the two numerical tapes differ, at least one strict pairwise comparison changes sign bit: identical strict comparisons would specify the same weak order of indices, which together with the common multiset specifies a unique tape. The decoder can compute both depths and choose a separating address before reading the bit. To get the fixed bank, enumerate all strict total orders on the distinct letters extending the order of already fixed values in each pattern. The specified three comparisons separate every one of these possibilities, including extraneous ones admitted by this order relaxation.

## Exact JavaScript replay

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
 if(out.size!==2)throw Error('fiber');
 const bank=[[4,9],[5,9],[7,5]].map(([i,j])=>[i-1,j-1]);
 for(const order of perm(V.map((_,i)=>i))){
  const val=order.filter(i=>V[i]!=null).map(i=>V[i]);
  if(val.some((x,i)=>i>0&&val[i-1]>x))continue;
  const r=V.map((_,i)=>order.indexOf(i));
  if(!bank.some(([i,j])=>(r[a[i]]<r[a[j]])!==(r[b[i]]<r[b[j]])))throw Error('fixed three');
 }
}
return [merged.size,keep.size];
```
