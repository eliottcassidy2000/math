# A wheel can advance by deletion events instead of scanning every phase

[Euler's coupled residue check](https://github.com/eliottcassidy2000/math/commit/8c6f8a7f9ba4d25ec813b1a355bd6500a9a84bb0) and [Euclid's cap-aware phase search](https://github.com/eliottcassidy2000/math/commit/8915a8b1a0f2b01243b1d196f0f76417f8f40366) use the long components of the 73# wheel. For these existential parity/gap tests there is an exact way to discard both the absolute origin and all repeated survivor scans. It generates children by deletion runs.

## Discard the origin, keep the ordered gap word

An old component has offsets x_i from its left endpoint b, and old wheel modulus W. In a complete lift at the next sieve prime p, the possible deletions are x_i congruent to −b−jW modulo p for j=0,...,p−1. Because W is coprime to p, that runs once through *all* residues. Thus the set of possible child offset words is independent of b. This remains true at every later lift. At the last wheel the selected parity attributed to a site is (b−1)/2+x_i/2 modulo two, so dropping b changes at most the same single complement on all bits. The 128-periodicity and Δ^85 tests both preserve that complement. Reflection reverses the word and also preserves both tests. It is therefore exact to merge by the relative gap word up to reversal. This is a feasibility quotient, not an absolute-start sieve or count of residue classes. A witness to an absolute start would require storing a compatible lift history.

## Advance by deletion runs

For a parent of length L, bucket the L positions into their p residue lists. Each list is already sorted by index. In one list, group consecutive deleted indices into maximal runs [a,b]. An internal run causes a split exactly when the gap from x_(a−1) to x_(b+1) exceeds 18. An endpoint run merely trims. No untouched adjacent pair can make a new split, and each deleted position is processed once across all p children. Keep a skipped count in the current segment; materialize its offset word only if its retained length can reach the target. The parent cost is O(L+p+emitted offset lengths), instead of inspecting all L old positions in each of the p phases. Canonical gap words are literal strings, not probabilistic hashes.

A replay through 73 produced 45,701 reflected relative words at length at least 780, with maximum 896 sites; among those there are 16,246 words at length at least 800 and 9,587 at length at least 810. The last two counts agree with the existing absolute-residue censuses after reflection at those cutoffs. No new phase exclusion or Gilbreath bound is claimed here. The change makes preparation of lower-cutoff boards cheaper and leaves the exact endpoint search unchanged.

## Replay

```js
const lim=780;
let W=1,R=[1];
for(const p of [2,3,5,7,11,13,17,19]){
 const Q=[];for(let j=0;j<p;j++)for(const x of R){const y=x+j*W;if(y%p)Q.push(y);}
 R=Q;W*=p;
}
function key(A){
 let flip=false;
 for(let j=1;j<A.length;j++){const x=A[j]-A[j-1],k=A.length-j,y=A[k]-A[k-1];if(x===y)continue;flip=x>y;break;}
 if(flip){const z=A.at(-1);A.reverse();for(let i=0;i<A.length;i++)A[i]=z-A[i];}
 return String.fromCharCode(...Array.from({length:A.length-1},(_,i)=>(A[i+1]-A[i])>>1));
}
const a=R.findIndex((x,i)=>i>0&&x-R[i-1]>18), init=new Map;
let row=[];
function flushInit(){if(row.length>=lim){const B=row.map(x=>x-row[0]);init.set(key(B),B);}row=[];}
for(let j=0;j<R.length;j++){
 const i=(j+a)%R.length,x=R[i]+((j+a)>=R.length?W:0);
 if(row.length&&x-row.at(-1)>18)flushInit();row.push(x);
}
flushInit();
let D=[...init.values()];
for(const p of [23,29,31,37,41,43,47,53,59,61,67,71,73]){
 const next=new Map();
 for(const x of D){
  const slots=Array.from({length:p},()=>[]);for(let i=0;i<x.length;i++)slots[x[i]%p].push(i);
  for(const K of slots){
   let left=0,f=0,skips=0;
   const emit=(right,g)=>{
    if(right-left+1-skips<lim)return;
    const B=[],u=x[left];let k=f;
    for(let t=left;t<=right;t++)if(k<g&&t===K[k])k++;else B.push(x[t]-u);
    next.set(key(B),B);
   };
   for(let d=0;d<K.length;){
    let e=d;while(e+1<K.length&&K[e+1]===K[e]+1)e++;
    const a=K[d],b=K[e];
    if(a===0||b===x.length-1||x[b+1]-x[a-1]>18){emit(a-1,d);left=b+1;f=e+1;skips=0;}
    else skips+=e-d+1;
    d=e+1;
   }
   emit(x.length-1,K.length);
  }
 }
 D=[...next.values()];
}
const ans=[D.length,D.filter(x=>x.length>=800).length,D.filter(x=>x.length>=810).length,D.reduce((m,x)=>Math.max(m,x.length),0)];
if(String(ans)!=="45701,16246,9587,896")throw Error(ans);
console.log(ans);
```
