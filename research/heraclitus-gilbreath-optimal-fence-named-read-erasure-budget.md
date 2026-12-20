# Seven fixed residue reads, five with feedback: identifying the 61 optimal fences

The [exact 61-class CRT census](https://github.com/eliottcassidy2000/math/blob/3d1cf9dc5681911e5f2c82d95ca2fe9c62d70e21/research/gilbreath-span-200-optimal-fence-census-and-permutation-components.md) and [marked rook-chart tree law](https://github.com/eliottcassidy2000/math/blob/ba4b1834e1ae5b2f02f5c8b1f8394b09b65c4eba/research/gilbreath-restricted-fence-rook-spectrum-and-joint-tree-law.md) measure repair distances and tree statistics. Here the unknown is **one of those 61 fences** and reading a prime reports its entire residue. The budget is worst-case and no prime can be read twice.

| Faults | Fixed bank | Adaptive |
|---|---:|---:|
| None | 4 | 4 |
| One flagged erasure | 7 | 5 |
| One unflagged incorrect residue | Impossible | Impossible |

The unique minimum noiseless fixed bank is {47,53,61,71}. The unique minimum erasure-safe fixed bank is {37,41,47,53,61,67,71}; all seven are forced by pairs of fences differing at just two primes. With one erasure, the sharp first reads under feedback are **37,47,53,61,67,71**, not 41. The noiseless four-read first reads are 37,41,43,47,53,61,67,71. So knowing that a prime belongs to the unique optimal fixed protection does not make it a sharp adaptive first move.

For the unflagged obstruction, the CRT representatives 288307169398435071499165007 and 409191562620371945571517817 differ only at 47 and 71. Give a common full report that takes one disagreeing coordinate from each fence and the common values elsewhere. The transcript is attainable with one wrong read for either fence regardless of adaptive query order or early stopping.

## Complete verification

A fixed set separates all fences after e flagged erasures iff it hits every pair's difference mask at least e+1 times. There are exactly 15 inclusion-minimal pair masks. A distance-two pair forces both registers when e=1, establishing the seven-prime lower bound without relying on the adaptive search.

For adaptive identification, the state is (candidate-mask S, unread primes M, erasures-left e, read budget k). Partitions of S are its residue classes at a proposed p. A successful p leaves a successful (nonempty) state for every reported residue, with budget k−1; if e=1 it must also allow the unchanged S after erasure, now with e=0. Remove p in all branches. This is a minimax equivalence by induction in k, not a greedy approximation. An uninformative prime is never useful: on a reliable report no candidates are removed, and a strategy that instead omits that question may budget for the erasure later. The checks used 22,484 memoized states. Given the exact A and P from the linked census, the core replay is:

```js
const ds = [...new Set(A.flatMap((a,i) => A.slice(i+1).map(b =>
  a.reduce((m,r,j) => m | ((r!==b[j]) ? 1<<j : 0),0))))];
const ms = ds.filter(m => !ds.some(n => n!==m && (m&n)===n));
if(ms.length!==15) throw Error("pair census");
const pop = n => n.toString(2).replace(/0/g,"").length;
const all = (1<<P.length)-1, W=A.map((_,i)=>1n<<BigInt(i));
for(const [e,k,bank] of [[0,4,[47,53,61,71]],[1,7,[37,41,47,53,61,67,71]]]){
  const target=bank.reduce((m,p)=>m|(1<<P.indexOf(p)),0);
  const good=[];
  for(let m=0;m<=all;m++) if(pop(m)<=k && ms.every(n=>pop(m&n)>e)) good.push(m);
  if(good.length!==1 || good[0]!==target) throw Error("fixed");
}
const Q=P.map((_,j)=>[...new Set(A.map(a=>a[j]))]
  .map(r=>A.reduce((s,a,i)=> s|(a[j]===r ? W[i]:0n),0n)));
function viable(S,M,e,k,j) {
  const B=Q[j].map(q=>S&q).filter(Boolean);
  if(B.length<2)return false;
  const N=M^(1<<j);
  return (!e || can(S,N,0,k-1)) && B.every(t=>can(t,N,e,k-1));
}
const cache=new Map();
function can(S,M,e,k){
  if(!(S&(S-1n)))return true;
  if(k<=0)return false;
  const key=[S,M,e,k].join("/");
  if(!cache.has(key))cache.set(key,P.some((_,j)=>
    (M>>j&1) && viable(S,M,e,k,j)));
  return cache.get(key);
}
const S=(1n<<BigInt(A.length))-1n;
for(const [e,k,first] of [[0,4,"37,41,43,47,53,61,67,71"],[1,5,"37,47,53,61,67,71"]]){
  if(can(S,all,e,k-1))throw Error("lower bound");
  if(P.filter((_,j)=>viable(S,all,e,k,j)).join()!==first)throw Error("roots");
}
```

This identifies an admissible composite fence, not an actual consecutive-prime window. What survives is the named-probe distinction: low-cost repair edges supply confusion witnesses, but a decision tree can protect a branch without carrying every register forced on the entire fixed bank.
