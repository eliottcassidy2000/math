# Adaptive mixed fence faults: exact through three errors and an all-budget obstruction

[Hardy's fixed-bank law](https://github.com/eliottcassidy2000/math/blob/6240cd99a92e69dd1e51733c123f940edeb88409/research/hardy-gilbreath-fence-arbitrary-fixed-fault-budget.md) is ceil(7(e+2f+1)/2). On the same [61-class certificate](https://github.com/eliottcassidy2000/math/blob/3d1cf9dc5681911e5f2c82d95ca2fe9c62d70e21/research/gilbreath-span-200-optimal-fence-census-and-permutation-components.md), adaptive named residue queries with repeats need exactly
```
f wrong replies           0   1   2   3
no erasures               4   6   9  12
e flagged erasures       4+e 6+e 9+e 12+e
```
With unlimited repeats the erasure charge is **exactly additive for every f**: a strategy simply retries a flagged read, and conversely an adversary can place all e erasures first. The exact adaptive law beyond f=3 is not claimed.

## All-budget lower bound from three fences that never give three answers

There are 205 unordered triples in the census on which every individual prime shows at most two distinct residues. One is 176102907006113870583544277, 44285101042355648261867537, 240155572394311540996529957 (nonnegative CRT representatives). Restrict the answer to either of the at most two represented residues; each nonconstant question separates a singleton from the other two. For any three surviving possibilities with remaining error budgets a,b,c≥0, a truthful-to-the-pair answer reduces only the singleton's budget. If it stays nonnegative, induction needs another a+b+c+1 reads. If it drops below zero, the surviving pair needs b+c+1 reads, where b,c are their budgets. For the pair, the adversary can maintain a common transcript for b+c more reads, spending one unit for one candidate when different answers would be truthful. In both cases the original triple needs at least a+b+c+2, and constant questions do not improve this. In fact this bound is exact on the triple alone, by induction on the sum of budgets: either answer removes at least one unit, and any survivor-pair branch has its two-budget cutoff. Hence the full 61-class model needs at least **e+3f+2** for all f, a stronger asymptotic lower bound than two-fence distance alone. The difference of one read in the checked cases f=1,2,3 comes from the remaining candidates, not this triple.

## Exact finite minimax replay

A state is the list S_0,…,S_f of disjoint masks for candidates compatible with exactly j false answers. Strip leading empty masks to normalize the remaining budget. On agreement mask G, move S_j∩G to the same layer, and S_j\G to the next. All unused residue values give the same G=0 branch. Eliminate a constant query as its truthful branch would only burn a read. If two candidates have full budget f remaining, a remaining horizon of at most 2f can't succeed (balance their inconsistent answers). The recursion handles all transcripts regardless of when repeats occur. Here A and P are the residue array and prime list in the linked census.

```js
const W=A.map((_,i)=>1n<<BigInt(i)), F=W.reduce((a,b)=>a|b,0n);
const Q=P.map((p,j)=>{const m=new Map;
 A.forEach((a,i)=>m.set(a[j],(m.get(a[j])||0n)|W[i]));return [...m.values()];
});
const memo=new Map;
function can(S,k){
 while(S.length>1&&!S[0])S=S.slice(1);
 let U=0n;for(const s of S)U|=s;
 if(!(U&(U-1n)))return true;
 if(!k || (S[0]&(S[0]-1n))&&k<=2*(S.length-1))return false;
 const key=[...S,k].join(",");if(memo.has(key))return memo.get(key);
 const answer=Q.some((Qj,j)=>{
  const G=Qj.map(g=>g&U).filter(Boolean);if(G.length<2)return false;
  if(G.length<P[j])G.push(0n);
  return G.every(g=>can(S.map((s,i)=>(s&g)|(i?S[i-1]&~g:0n)),k-1));
 });
 memo.set(key,answer);return answer;
}
for(const [f,k] of [4,6,9,12].entries()){
 const S=[F,...Array(f).fill(0n)];
 if(can(S,k-1)||!can(S,k))throw Error([f,k]);
}
let triples=0;
for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)for(let k=j+1;k<A.length;k++)
 if(A[i].every((x,t)=>x===A[j][t]||x===A[k][t]||A[j][t]===A[k][t]))triples++;
if(triples!==205)throw Error("binary triples");
```

One wrong reply can be corrected in six reads with [at most one repeat](https://github.com/eliottcassidy2000/math/blob/98d48aab8b1e11c7b307f4b9410d35a1fc966412/research/heraclitus-gilbreath-repeated-read-minimax-and-contingency-cube.md); here no per-prime cap was imposed. These are lookup budgets on a finite model, not Gilbreath's conjecture.
