# The first-excess location bound reaches 242 decimal lanes

At fold m=2b−1 consider the central-word carry model of [the sparse first-excess expansion](https://github.com/eliottcassidy2000/math/commit/00d357de0868c474054efa16ef4cfa2433de1c52). Let C=binom(2b−1,b), L=2b−1. The error after the zero-carry and one-state terms is bounded above by

    tr([[C,1],[C,L]]^r) − C^r − r C^(r−1) − L^r.

The matrix overcounts paths by forgetting signs but remembering where each nonzero excursion opens. Entering a nonzero state from zero has weight exactly 1 if legal, remaining nonzero has weight ≤L, and returning to or remaining at zero has weight ≤C. Given the set of nonzero positions there is at most one actual signed path: its signs are forced at openings and retained up to the antiperiodic seam. The binary-status cycle contributes once to the trace, so this majorizes each path. Remove the all-zero term and the r one-state terms. An entirely nonzero antiperiodic path cannot occur, so also remove L^r. These removals are disjoint for r≥2. This preserves the exact one-state term that sees the named parity defect.

In decimal the sufficient condition is that 11 times this remainder is less than 4 C^(r−1), since the difference between the best and next one-state term is 4 C^(r−1)/11. The condition holds for every integer 2≤r≤242; the same bound ceases to certify at r=243. This is only the **central-word** sector, not an exclusion of the noncentral residues. The replay needs no large radix-space convolution.

```js
const C=92378n,L=19n;
let a=1n,b=0n,c=0n,d=1n,p=1n,l=1n;
for(let r=1n;r<=243n;r++){
 [a,b,c,d]=[a*C+b*C,a+b*L,c*C+d*C,c+d*L];
 p*=C;l*=L;
 if(r<2n)continue;
 const E=a+d-p-r*(p/C)-l;
 if((11n*E<4n*(p/C))!==(r<=242n))throw Error(String(r));
}
```

Archive links: [Golay excursion depth versus the carry count](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/euler_golay_excursion_depth_vs_carry_exact_eleven_identity_20261212.md), [March domino transfer modes](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-217-transfer-matrix-gk.md), and [weighted lag budgets](https://github.com/eliottcassidy2000/math/commit/3379d0002d863330b54187d3dcd61578ad0dc3b2). This is a carry-fiber comparison, not a claim about pi digits.
