# A record-chosen comparison bit is sufficient at sharp four-gram width

At width thirteen retain the first and last four positive integer half-gaps and the directed four-gram multiset. Consider only tapes admissible modulo 3 and 5, allowing each tape its own start residue at each prime. **If any two tapes with the same record have different local first-failure depths, those are the only two tapes with the record.** Consequently one comparison, *chosen from the record*, suffices to determine the local first failure. One Boolean answer suffices even when ties are possible.

This is stronger than the absence of one universal signed comparison address: [two records refute a universal address](https://github.com/eliottcassidy2000/math/blob/22941764a9ae2eebdcbfc4c055f83e8b8eea30f2/research/gilbreath-width-thirteen-no-universal-signed-gap-comparison.md). It also differs from the [fixed exact gap-nine read](https://github.com/eliottcassidy2000/math/blob/e6fa798d450d25f3fe0f0816e551c183e2e8936b/research/gilbreath-fourgram-gap-nine-and-arbitrary-modulus-blindness.md): the latter returns an integer. In particular, the two-candidate rule also lets one set a record-chosen threshold for that exact address. The underlying model is still the finite tape wheel, not the actual prime-2 wall.

## Exhaustive certificate over an unbounded alphabet

A depth mismatch means the common prefix up to, but not including, the first differing gap is live (all its leading entries equal 1). The positive live four-letter prefixes surviving modulo 3 and 5 are exactly `(1,2,4,6)` and `(1,2,4,8)`, by the [sharp-width proof](https://github.com/eliottcassidy2000/math/blob/9571c5c540814d028e2030307e8c0887d5bd149b/research/gilbreath-fourgram-sharp-all-prime-admissible-width-thirteen.md#why-widths-at-most-twelve-fail).

1. Each hidden position has multiplicity four in the single-letter inventory of the four-grams. Subtract the contributions of the pinned ends; the hidden multiset is determined. Thus every second tape permutes five hidden positions.
2. For each such permutation cancel identical indexwise four-grams and match all uncanceled four-grams by a bijection. Force their matching letters equal. Prefix letters must stay distinct. The result is a general equality partition, not necessarily the exact partition. **Enumerate all coarsenings preserving the four distinct prefix classes**, so ties between formerly independent class symbols are explicitly included.
3. Up to the first different gap, enumerate all exact live appends. The right-flank map consists of nested absolute differences; invert it from output 1 by taking each nonnegative preimage and keep positive input. Exact class values must be distinct at this step, because step 2 already chose exact equality classes. For each prefix, test the two modular wheels with independently variable residues for the other classes. This leaves 43 ordered pattern/prefix states for the ending-6 prefix and 100 for ending-8.
4. For the *first* tape in each surviving state enumerate every alternate hidden permutation preserving the four-gram record on exact equality symbols. For a third tape to exist, it must be in this list by step 1. Again use the two modular tests; the residues of exact values already forced by the live prefix are shared between the first tape and the candidate. Unfixed values can be relaxed independently at each prime. **Exactly two candidate permutations remain in every one of the 143 states.** This gives the upper bound with no bound on the actual gaps.

Given the record, directly enumerate its admissible candidate tapes. If all depths agree, return the depth without reading a bit. Otherwise there are exactly two different tapes with the same letter multiset. If every ordered position comparison had identical truth values on them, their weak orders and hence their sorted-multiset assignments would coincide. So some ordered pair of addresses gives different answers to “is gap i less than gap j?”. Query that one bit. The [width-thirteen common-wheel alias](https://github.com/eliottcassidy2000/math/blob/9571c5c540814d028e2030307e8c0887d5bd149b/research/gilbreath-fourgram-sharp-all-prime-admissible-width-thirteen.md) makes zero bits impossible in the worst case.

## Exact replay

```js
function collect(k,w,P){
 let out=new Map(),idx=Array.from({length:w},(_,i)=>i),H=idx.slice(k,w-k);
 function perm(a){if(!a.length)return [[]];return a.flatMap((v,i)=>perm(a.filter((_,j)=>i!==j)).map(t=>[v,...t]));}
 for(const h of perm(H)){
  const B=idx.slice();h.forEach((x,i)=>B[k+i]=x);
  let diff=idx.slice(0,w-k+1).filter(i=>B.slice(i,i+k).some((x,j)=>x!==i+j));
  if(!diff.length)continue;
  function visit(i,used,M){
   if(i===diff.length){
    let C=B.map(x=>M[x]);if(M.every((x,j)=>x===C[j]))return;
    let t=new Map();function can(i){if(!t.has(i))t.set(i,t.size);return t.get(i);}
    let X=M.map(can),Y=C.map(can);
    out.set(X.join()+"/"+Y.join(),[X,Y,t.size]);return;
   }
   for(let z=0;z<diff.length;z++)if(!(used>>z&1)){
    let T=M.slice(),ok=true;
    for(let b=0;b<k;b++){
     let p=T[diff[i]+b],q=T[B[diff[z]+b]];if(p===q)continue;
     if(p<k&&q<k&&P[p]!==P[q]){ok=false;break;}
     let u=Math.min(p,q),v=Math.max(p,q);for(let j=0;j<w;j++)if(T[j]===v)T[j]=u;
    }
    if(ok)visit(i+1,used|1<<z,T);
   }
  }
  visit(0,0,idx.map((i)=>i<k?P.indexOf(P[i]):i));
 }
 return [...out.values()];
}function perm(a){if(!a.length)return [[]];return a.flatMap((v,i)=>perm(a.filter((_,j)=>j!==i)).map(p=>[v,...p]));}
function admits(A,B,n,p,joint=true){
 const x=Array(n).fill(0);x[0]=1%p;x[1]=2%p;const all=(1<<p)-1;
 function mask(a){let s=0,m=1;for(const g of a){s=(s+x[g])%p;m|=1<<s;}return m;}
 function walk(i){if(i===n){let a=mask(A),b=mask(B);return joint?(a|b)!==all:a!==all&&b!==all;}
 for(let a=0;a<p;a++){x[i]=a;if(walk(i+1))return true;}
 return false;}
 return walk(2);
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

function expand(C){
 const out=new Map();
 for(const [A,B,n] of C){
  const c=[0,1,2,3];function visit(i,m){
   if(i===n){const X=A.map(x=>c[x]),Y=B.map(x=>c[x]);if(X.some((x,j)=>x!==Y[j]))out.set(X.join()+"/"+Y.join(),[X,Y,m+1]);return;}
   for(let j=0;j<=m+1;j++){c[i]=j;visit(i+1,Math.max(m,j));}
  }visit(4,3);
 }return [...out.values()];
}
function compute(C){
let ret=[];
for(let j=0;j<2;j++) {
 let P=[1,2,4,[6,8][j]], bank=[];
 for(let [A,B,n] of expand(C[j])){
 let i=A.findIndex((x,i)=>x!==B[i]); if(![3,5].every(p=>ad(A,B,n,p,P.map(x=>x%p),false)))continue;
 const root=Array(n).fill(-1);P.forEach((x,j)=>root[A[j]]=x);
 function go(t,R,values){if(t===i){
   if([3,5].every(p=>ad(A,B,n,p,R.map(x=>x%p),false)))bank.push({A,B,n,R,values});
   return;
 }
 for(let u of ex(R))if((values[A[t]]===-1||values[A[t]]===u)&&!values.some((x,j)=>x===u&&j!==A[t])){
   let w=values.slice();w[A[t]]=u;go(t+1,[...R,u],w);
 }}
 go(4,P,root);
 }ret.push(bank);
}return ret;
}
function hist(a){return a.slice(3).map((_,i)=>a.slice(i,i+4).join(":")).sort().join("|")}
function variant(q,ps){const {A,n,R}=q,g=hist(A), variants=new Map();
for(const mid of perm(A.slice(4,9))){const B=[...A.slice(0,4),...mid,...A.slice(9)];
 if(hist(B)===g&&ps.every(p=>ad(A,B,n,p,R.map(x=>x%p),false)))variants.set(B.join(),B);
}
return [...variants.values()];}

const C=[6,8].map(g=>collect(4,13,[1,2,4,g]));
const B=compute(C);
if(String(C.map(v=>v.length))!=="505,505"||String(B.map(v=>v.length))!=="43,100")throw Error("census");
for(const V of B)for(const q of V)if(variant(q,[3,5]).length!==2)throw Error("third tape");
```
