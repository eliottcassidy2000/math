# Counting common probes at a prescribed overlap spacing

The [spacing spectrum](https://github.com/eliottcassidy2000/math/blob/7f15d7bd1dd2cb16ad986e0adbd0aaf8a65fa418/research/gilbreath-hard-overlap-complete-spacing-spectrum.md) determines when an admissible common six-step separator exists. The same forced core gives its *multiplicity*: on each residue class of the full wheel, the exact count is a polynomial in the spatial quotient, with explicit leading coefficient. This is about admissible words, not actual prime occurrences.

Use the [corrected overlap notation](https://github.com/eliottcassidy2000/math/blob/849cb6cf3689cd360b22671c6d81942ced4fadbc/research/gilbreath-hard-pair-all-overlap-lengths-forced-wheel-core.md). Let d be the half-spacing, T,U the old site lists, r the number of free controls, N=d−T_6 their sum, E=d+U_6−T_6 the shift between the copied lists, and C the forced core. There are 6−r shared gaps. Let P be the odd primes through 23 and M their product. For a given d, fix its class mod M.

## Exact count without sorting checkpoint cells

For each p let B_p be the residues missed by C mod p. A surviving configuration must keep at least one b∈B_p uncovered. A checkpoint x touches T_6+x and T_6+x+E. For a nonempty set J of required missing residues, it can consequently use exactly

    p − |J ∪ (J−E)|

classes mod p (the common translate by −T_6 does not affect the count). Inclusion–exclusion gives the number of locally admissible ordered (r−1)-tuples of checkpoint residues:
    
    L_p = Σ_(∅≠J⊂B_p) (−1)^(|J|+1) (p−|J∪(J−E)|)^(r−1).

This is a residue count; repeated entries are allowed at this stage. CRT gives ∏L_p ordered residue tuples. The order of checkpoints is restored by the simplex budget below, rather than multiplying a probability and rounding.

Replace checkpoints by the r positive control lengths. At fixed N mod M the first r−1 control residues determine the last one, and are in bijection with the checkpoint residue tuples. For each permitted r-tuple of residues choose c_i to be its smallest positive representative, except c_1 must be ≥5. Put each full control equal to c_i+M k_i for a nonnegative integer k_i. The count for the tuple is exactly

    binom((N−Σ c_i)/M+r−1, r−1),

with value zero if N<Σc_i. Summing over permitted tuples counts the words exactly; there is no overcount because every control word gives a unique residue tuple and quotient composition. Once N≥r(M+4), no term is truncated. In particular the unrestricted count has leading term

    ( ∏_(p∈P) L_p / p^(r−1) ) · N^(r−1)/(r−1)!.

For an allowed alternating phase do the same using 2M, with each control residue's parity pinned; CRT chooses exactly one mod-2 component. The numerator remains ∏L_p and the leading term above is divided by 2^(r−1). Endpoint parity and the forced suffix must first agree.

There is also an all-order identity without expanding the residue tuples: the (r−1)-st forward difference in steps of M of the unrestricted count is exactly ∏L_p once all terms are active. The next difference vanishes. With parity imposed use steps of 2M. Thus the counting polynomial and the earlier cap recurrence are different refinements of the same quotient-composition mechanism.

## Checks at the first allowed spacings

The local factors at the more restrictive wheels p=11,13,17,19 are:

| Earlier window, r, d | 11 | 13 | 17 | 19 |
|---|---:|---:|---:|---:|
| A, 2, 388 | 9 | 13 | 17 | 19 |
| A, 3, 388 | 113 | 169 | 289 | 361 |
| A, 4, 388 | 1115 | 2197 | 4889 | 6847 |
| A, 5, 388 | 12081 | 28561 | 82033 | 129409 |
| B, 5, 137 | 11491 | 24897 | 82657 | 130321 |

These factors apply across each entire corresponding class mod M; the leading coefficient generally changes with the full class even though *existence* is eventually determined by a smaller modulus. The extra wheels can lower density without eliminating a single eventual spacing.

```js
const A=[0,1,3,4,6,9,10],B=[0,3,5,6,8,11,12];
function local(T,U,r,d,p){
 const mod=x=>(x%p+p)%p,E=d+U[6]-T[6];
 const C=new Set([...T,...U.map(z=>d+z),...U.slice(0,7-r).map(z=>d+E+z)].map(mod));
 const B=Array.from({length:p},(_,i)=>i).filter(i=>!C.has(i));
 let total=0;
 for(let mask=1;mask<(1<<B.length);mask++){
  let J=new Set(),k=0;
  for(let j=0;j<B.length;j++)if(mask>>j&1){k++;J.add(B[j]);J.add(mod(B[j]-E));}
  total+=(k%2?1:-1)*(p-J.size)**(r-1);
 }
 return total;
}
const got=[[A,B,2,388],[A,B,3,388],[A,B,4,388],[A,B,5,388],[B,A,5,137]]
 .map(([T,U,r,d])=>[11,13,17,19].map(p=>local(T,U,r,d,p)));
if(JSON.stringify(got)!=="[[9,13,17,19],[113,169,289,361],[1115,2197,4889,6847],[12081,28561,82033,129409],[11491,24897,82657,130321]]")throw Error(got);
```

The finite-difference count connects the Gilbreath wheel with the earlier [polygonal tiling and finite-quotient work](https://github.com/eliottcassidy2000/math/blob/bfabba66c8cb5d43c2741370985de5245307d173/research/first-42-three-flat-tiling-quotients-and-Paley-flags.md) only in its method: the residue tile sets the allowed directions, and the quotient allocations have simplex counts. No conclusion about a prime-side height bound follows.
