# Sharp robust integral gluing in ranks one through four

This is the lattice-valued extension of the [robust scalar gcd read](https://github.com/eliottcassidy2000/math/blob/f4e9ef1f3890bfb38acb2e52f7bd906ff9838e0c/research/prouhet-errors-erasures-factorization-free-robust-gcd.md). It is a finite integral comparison test for an absolute-shtuka candidate, not a global construction.

## Gluing before any prime is chosen

Work in one marked ambient free abelian lattice. Honest rank-one reports Z v_i are sublattices of the unknown target L of rank k. Allow e disclosed erasures and t arbitrary replacements by ambient submodules. If J is the reported index set, use
```
D = intersection over T ⊂ J with |T|=t of (sum over i ∈ J\T of reported submodule i).
```
This reconstructs L for every fault pattern iff every set obtained from the honest bank by deleting up to e+2t indices generates L. For sufficiency, one summand of the outer intersection uses only honest modules, and every such sum contains enough remaining honest modules to contain L. For necessity, take a fatal set of at most e+2t deletions; realize them as erasures, replacements by zero, and exclusions in T. The selected sum is then proper, and so is the intersection. Work with enough survivors to choose T. In rank one this is precisely the valuation order statistic.

A finite set generates L iff it spans L/pL for every prime p: a nonzero finitely generated quotient has nonzero reduction for some p. Thus with r=e+2t+1 the condition is that every field hyperplane misses at least r honest labeled vectors. In particular, the binary matrix of columns in L/2L generates a binary [n,k,≥r] code. The [Griesmer lower bound](https://www.bitsavers.org/pdf/ibm/IBM_Journal_of_Research_and_Development/045/ibmrd0405M.pdf#page=1) gives n≥sum_{j=0}^{k−1} ceil(r/2^j): puncture on the support of a minimum word of weight d; the remaining code has dimension k−1 and distance at least ceil(d/2) because the two representatives x and x+c have weights summing to 2 times their common outside weight plus d. Iterate.

## Binary columns attain the bound simultaneously at all primes for k≤4

The full bank of nonzero 0–1 columns in k coordinates has length 2^k−1 and margin 2^(k−1) at every prime: solve a nontrivial linear equation for one pivot coordinate to see at most 2^(k−1) zeros in the whole cube, including zero. Concatenating banks adds their margins. Thus it suffices to give a base bank for each smaller positive remainder r<2^(k−1). Report vectors refer to a conceptual basis of L; the decoder does not need to know that basis.

- k=1: repeat one generator. For k=2 the remainder-one bank is the basis.
- k=3: for remainders 1 and 2 take the basis and the basis plus the all-ones column, respectively. For remainder 3 delete any one column of the full bank. Their lengths are 3, 4, 6.
- k=4: remainder 1 uses the basis; remainder 2 uses the basis plus the all-ones column. For remainder 4 take the eight affine cube columns (1,x), x in {0,1}³; for remainder 3 drop any one. Their binary margin is 4 and at least 3, respectively. Moreover every binary-independent quadruple from this cube has determinant ±1 over Z: subtracting the all-ones column after converting 0–1 entries to signs prices its determinant by 8, and the 4×4 sign determinant has absolute value at most 16. The original determinant is odd and at most 2 in magnitude.
- k=4, remainders 6 and 5: from the full 15-column bank remove respectively the triple 1100,1010,0110 and that triple together with 0001. Modulo 2 the triple sums to zero, so each hyperplane contains at least one of the deleted triple. In odd characteristic the only hyperplanes meeting seven nonzero cube columns are coordinate-zero and coordinate-equality hyperplanes: after pivoting, every assignment must give a pivot bit. Each other nonzero coefficient must then give pivot 1 on its own, and there cannot be two since their joint assignment gives pivot 2. Every such maximal hyperplane contains at least one member of the same deleted triple. Hence all fields see at most six retained columns in a hyperplane. This gives margins 6 and 5 at lengths 12 and 11. Remainder 7 simply deletes any one column.

Thus in rank four the exact lengths for r=1,...,8 are 4,5,7,8,11,12,14,15, and each further block of eight in r adds fifteen reports. Example: one wrong plus one erased gives r=4, so exactly eight integral columns suffice in rank four. The lattice itself is recovered, not just its determinant or its reductions separately. This does not control the height of an unknown basis of L, nor furnish simultaneous Frobenius transport.

## Small replay

```js
const F=Array.from({length:15},(_,i)=>i+1),E=[1,2,4,8],C=F.filter(i=>i&8);
const banks=[E,[...E,15],C.slice(1),C,F.filter(i=>![3,5,6,8].includes(i)),F.filter(i=>![3,5,6].includes(i)),F.slice(1),F];
for(const p of [2,3,5,7,11])for(let j=0;j<8;j++)for(let n=1;n<p**4;n++){
 let a=Array.from({length:4},(_,i)=>Math.floor(n/p**i)%p);
 let w=banks[j].filter(v=>a.reduce((s,x,i)=>s+x*((v>>i)&1),0)%p).length;
 if(w<j+1)throw Error([p,j,n,w]);
}
```
The replay is a control, while the hyperplane proof establishes all primes.
