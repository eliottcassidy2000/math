# Joint Pfaffian ladder probabilities and coprime power factors

Two exact extensions of the seminar's marked symplectic comparisons, one statistical and one deterministic.

## The chance that one flag reads *every rung*

[Hadamard's flag law](https://github.com/eliottcassidy2000/math/blob/91b8508bfcc5e07c834267746d27d14dc8dd008a/05-knowledge/results/hadamard_random_pfaffian_flag_primary_ladder_20261212.md) computes the chance of a designated prefix attaining the necessary valuation at a chosen cutoff. The joint event that **all useful prefixes of the same flag** attain their respective cutoffs also has a product formula. On one irreducible p put Q=q^deg(p). List the positive paired lengths in decreasing bands of equal length, with band sizes b_i (each counts pairs, not vectors). A flag of 2r spokes uses t_i of the pairs in each band in turn, taking the first min(r,sum b_i) pairs. Then the exact probability for the designated full ladder at p is
```
product_i product_(j=0..t_i−1) (1−Q^(−2(b_i−j))) (1−Q^(−1)).
```
The events are independent across p by the same CRT surjection as in the one-rung proof. This formula concerns a *single* shared flag and its designated prefixes, not an independence assumption between nested cutoffs.

To prove it, first clear the rows of every strictly longer band when it has been fully used. Its previous successful last prefix makes the square matrix of that band's pivot columns invertible. At the next two-row step, the new rows in the next band remain independent uniform after clearing the older columns: their uncleared coordinates are freshly uniform, and the row operations only add determined combinations of earlier rows. Within a band the already selected rows span a nondegenerate symplectic subspace (the preceding successful prefix). Project the next two rows onto its symplectic orthogonal complement, of dimension 2(b_i−j). The new two-by-two Gram is nonsingular iff those two projected vectors pair nontrivially. The first must be nonzero, probability 1−Q^(-2(b_i−j)); the second must avoid its orthogonal hyperplane, probability 1−Q^(-1). This establishes the conditional factor at every step, proving the formula.

At one binary primary with two pairs, the probability that the final four-spoke report succeeds is 20160/65536 in both length patterns. The chance that **both** the two- and four-spoke prefixes succeed is 11520/65536 for a tie and 9216/65536 for distinct lengths. In general with a full band of b pairs, the joint-to-final probability ratio is (1−Q^(-1))^b / product_(i=0..b−1)(1−Q^(-(2i+1))). Thus powering final-rung success is not a valid proxy for this joint event. For a full ladder with fixed pair count, splitting an equal-length band decreases the joint probability, as replacing product_(k=1..b)(1−Q^(-2k)) by the corresponding two shorter products decreases it.

```js

const rank=A=>{A=A.slice();let q=0;for(let j=0;j<8;j++){let i=q;while(i<A.length&&!(A[i]>>j&1))i++;if(i===A.length)continue;[A[i],A[q]]=[A[q],A[i]];for(let k=q+1;k<A.length;k++)if(A[k]>>j&1)A[k]^=A[q];q++;}return q;};
const dot=(x,y)=>{let z=x&y,r=0;while(z){z&=z-1;r^=1;}return r;};
const J=x=>((x&5)<<1)|((x&10)>>1);
let hom=0,split=0,full=0;
for(let z=0;z<65536;z++){
 const a=[0,1,2,3].map(i=>z>>(4*i)&15);
 if(rank(a)!==4)continue;full++;
 if(dot(J(a[0]),a[1]))hom++;
 if(dot(J(a[0]&3),a[1]&3))split++;
}
if(String([hom,split,full])!=="11520,9216,20160")throw Error([hom,split,full]);
console.log({hom,split,full});
```

## Paley power-root symmetry is unchanged by every factor prime to six

[Gauss's full Paley automorphism maximum](https://github.com/eliottcassidy2000/math/blob/269e2df22584caf75cb80669f380bce5d7eeaa53/05-knowledge/results/gauss_paley_power_root_full_automorphism_maximum_20261212.md) for exponent k=2^a3^e stays exactly the same for **every exponent k M with M coprime to six**. In fact every individual automorphism group occurring for k also occurs, conjugacy unchanged, for k M.

If T^(kM)=A, then U=T^M is again a physical adjacency: an odd power of an alternating symmetric adjacency is alternating and symmetric. It satisfies U^k=A and Aut(T) is contained in Aut(U). Conversely, for any physical U with U^k=A the nonzero part of A has order three and its zero part has dimension one. U commutes with A, vanishes on that one-dimensional zero part, and U^(3k) is identity on the complementary part. Take a positive odd l with lM≡1 mod 3k (choose its parity by adding 3k if needed). The physical adjacency T=U^l has T^M=U on both parts, and therefore T^(kM)=A and Aut(T)=Aut(U), since both are powers of one another. This proves both directions for the maximum, including the nontranslating case at 157. Factors prime to six can still change how many other roots exist.

For translation-invariant roots at the maximal feasible multiplier group, the Fourier quotient proof directly gives a count for the added factors: each doubling cycle of length l0 has gcd(3^e M,2^l0−1) admissible scalar choices when the old 3-torsion test passes. The feasibility is unchanged, since the target scalar has order three. At the least translating index for e>0, l0=2·3^e and the cycle count is 3^(v−t); the new count is gcd(3^e M,2^(2·3^e)−1)^(3^(v−t)). More generally the symmetry argument applies to any symmetric alternating target with a one-dimensional zero part and a known odd order on the nonzero part, taking M coprime to that order and to two.
