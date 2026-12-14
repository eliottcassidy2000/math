# The Fermat omission cycle is a three-pair sliding window

**Finite-exact.** In the large-prime-only bank of distinct slots modulo 274177, keep all twelve marked slots. At 68,359 erroneous replies and one flagged erasure, omit the free slot 0 and exactly six nonconstant slots. These banks are optimal by the [capacity-two nonconstant upper bound](https://github.com/eliottcassidy2000/math/commit/67d19f8f90cb7bc2cd3367bdaacc2a618152d0bb). Both the whole quotient and full local phase have this bound; the mixed-prime model is different.

The new claim is an explicit pair decomposition of the [independently found exchange cycle](https://github.com/eliottcassidy2000/math/blob/71f397e101635875f3e9076acf1fd48e85428494/research/fermat_phase_six_omission_exchange_cycle_20261214.md). Make a graph on these optimal omission sets, joining two if exactly two nonconstant slots are replaced. The component containing the [two known completions of the four-slot core](https://github.com/eliottcassidy2000/math/blob/ae653f3651941c0b168ea7422e39c9e745b78504/research/fermat_phase_capacity_two_exact_six_omissions_20261214.md) is **exactly a 64-cycle**. It also contains [the independently found six-slot bank](https://github.com/eliottcassidy2000/math/blob/250fdb2d3151e69a38d555299f65690bdbfcf8f9/research/ramanujan_fermat_lag14_independent_hole_witnesses_20261214.md). All 64 vertices are isolated if moves only replace one slot. This is a component classification, not a count of all optimal banks.

## One exhaustive local check plus a symmetry

The named lag-14 edges have full distance 136722 and allowance two. All other lags have distance at least 136758, so seven omissions cannot violate the required 136720 at those lags. Feasibility of any six nonconstant omissions after also discarding 0 is therefore exactly the edge load constraint on the lag-14 mask. All nonzero masks have at least 18 edges, so every member of a feasible six-set has weight at most 128−5·18=38.

Let A={54417,117618,150639,166862,175224,242218}. To enumerate every bank sharing at least four slots with A, choose one of its 15 four-subsets. Compute U, the edges used at least once by the core, and S, those used twice. A fifth or sixth slot must avoid S. Two available slots can be added together iff their intersection avoids U. Running that complete test without enforcing the twelve retained physical labels gives precisely two different banks, 4^5 A and 4^(−5) A modulo the prime, each sharing exactly four entries with A. In particular it gives no single-slot replacement even in the larger unmarked search.

Multiplication by 4 rotates the lag-14 masks. It therefore preserves the unmarked search and carries the exact local neighborhood at A to every translate. The 64 translates are distinct and none uses a forbidden retained slot; this last check is necessary because rotating an arbitrary bank need not preserve the marked boundary. Since 5 generates Z/64, the entire connected component under two-slot replacements is the cycle A_j=4^(5j) A. No edge can leave the cycle.

## The exact sliding-window dictionary

The pair entering A_j from A_(j−1) is P_j=A_j minus A_(j−1). The 64 pairs P_j are mutually disjoint. Each A_j is exactly the union of P_j, P_(j−1), and P_(j−2), so **128 physical slots** serve as 64 two-slot tiles, and the banks are consecutive three-tile windows. This gives a bijection, with inverse taking the three tile labels and reading the last index in their cyclic order. Forgetting the order of the two slots in each tile loses nothing about local reconfiguration; forgetting the cycle order loses the distinction between consecutive and nonconsecutive three-tile sets. In the ambient Johnson replacement metric, the distance is 2·min(3, cyclic distance), whereas the admissible paired-move distance can reach 32.

This is a concrete counterpart of the [marked tournament deletion ports](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gauss-deletion-flags-and-square-sum-component-ports.md): record the legal move before forgetting labels. The single-slot and paired-slot graphs have radically different components even though the vertices are the same. No theorem about all tournament metagraphs follows.

## Overlay with the capacity-one pairing

The pairs in the sliding window are not the [capacity-one disjoint pairs](https://github.com/eliottcassidy2000/abstract-structures/blob/e1f694dac0298c97f82de4f8087d82f2b27da2bd/abstract-concepts/fermat-phase-quotient/lag14-short-cut-compatibility.md). Each sliding-window pair shares exactly **two** critical edges. Their union, however, is precisely the same 128 minimum-weight slots. Write x_j=4^j·54417 and y_j=4^j·117618. These are two distinct rotations of length 64. The window pairs are (x_j,y_j), whereas the capacity-one partners are (x_j,y_(j+21)). The root compatibility check finds 76534=4^21·117618 as the unique disjoint minimum-weight partner of 54417; rotating proves the full matching. Because gcd(21,64)=1, the two matchings overlay to **one alternating 128-cycle**. Choosing the direction from x to y, their permutation matrices are the identity and the shift by 21. Composing one with the inverse of the other gives a 64-step permutation on the x shore. The ordered shore labels are needed to retain the shift; the uncolored overlay alone cannot tell which matching spends two shared edges.

## Replay

```js
const p=274177, keep=new Set([230600,211838,113579,173483,50230,213198,267043,42555,155399,94949,133547,135026]);
const S=new Uint8Array(p);for(let x=0;x<p;x++)S[x*x%p]=1;
const R=Uint8Array.from(S,(_,x)=>S[((x+2)**2+p-2)%p]),bits=new Uint8Array(64);
const L=new Int32Array(p), H=new Int32Array(p), W=new Uint8Array(p), pool=[];
for(let k=1;k<p;k++){
 for(let j=0,x=2**19*k%p;j<64;j++,x=x*4%p)bits[j]=R[x];
 let w=0,lo=0,hi=0;
 for(let j=0;j<64;j++)if(bits[j]!==bits[(j+14)&63]){w++;if(j<32)lo|=1<<j;else hi|=1<<(j-32);}
 L[k]=lo;H[k]=hi;W[k]=w;if(w<=38)pool.push(k);
}

const root=[54417,117618,150639,166862,175224,242218];
const key=A=>A.slice().sort((a,b)=>a-b).join(",");
function shift(A,n){let q=1;while(n--)q=q*4%p;return A.map(k=>k*q%p);}
if(Math.min(...W.slice(1,65000))!==18||W.slice(65000).some(w=>w<18))
 throw Error("nonconstant support floor");
for(let j=0;j<64;j++){
 let n=0;for(const k of root)n+=((j<32?L[k]:H[k])>>>(j%32))&1;
 if(n>2)throw Error("root feasibility");
}
const r=[];for(let j=0;j<64;j++)r.push(shift(root,5*j));
const K=new Set(r.map(key));if(K.size!==64||r.some(A=>A.some(k=>keep.has(k)||W[k]!==18)))throw Error("rotation orbit");
if(shift(root,64).join()!==root.join())throw Error("period");
for(const witness of [[175224,117618,54417,65077,166862,77129],[197643,65792,78287,43806,178804,106204]]){
 if(!K.has(key(witness)))throw Error("peer witness");
}
const all=new Set();
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++){
 const core=root.filter((_,h)=>h!==i&&h!==j);
 let a=0,b=0,c=0,d=0;
 for(const k of core){c|=a&L[k];d|=b&H[k];a|=L[k];b|=H[k];}
 const B=pool.filter(k=>!core.includes(k)&&!(c&L[k])&&!(d&H[k]));
 for(let u=0;u<B.length;u++)for(let v=0;v<u;v++)if(!(L[B[u]]&L[B[v]]&a)&&!(H[B[u]]&H[B[v]]&b)){
  const A=[...core,B[u],B[v]];
  if(key(A)!==key(root))all.add(key(A));
 }
}
if(all.size!==2||!all.has(key(r[1]))||!all.has(key(r[63])))throw Error("exact neighbor census");
const cards=r.map((A,i)=>A.filter(k=>!r[(i+63)%64].includes(k)));
const U=new Set(cards.flat());
if(U.size!==128||cards.some(C=>C.length!==2)||r.some((A,i)=>key(A)!==key([...cards[i],...cards[(i+63)%64],...cards[(i+62)%64]])))throw Error("paired window");

const x=cards[0][0],y=cards[0][1];
const minCount=W.filter(w=>w===18).length;
const d=(u,v)=>!(L[u]&L[v])&&!(H[u]&H[v]);
const z=[...U].filter(k=>d(x,k)), xx=new Set(Array.from({length:64},(_,j)=>shift([x],j)[0]));
function pc(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}
if(minCount!==128||U.size!==128||xx.has(y)||z.join()!=="76534"||shift([y],21)[0]!==z[0]||
 pc(L[x]&L[y])+pc(H[x]&H[y])!==2)throw Error("two matchings");
console.log({n:K.size,oneReplacement:0,twoReplacements:2,shiftStep:5,cards:cards.slice(0,3),rootNeighbors:[...all]});
```
