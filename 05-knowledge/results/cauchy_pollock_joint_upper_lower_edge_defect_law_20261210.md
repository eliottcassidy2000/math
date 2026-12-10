# The two Pollock integer-edge defects have a coupled law

The upper and lower shell corrections share the same arithmetic address. For centered adjusted index total S≡r mod 5, with r=0,1,2,3,4, this note gives the **joint** limiting law of the two loss terms as the shell energy grows. It uses [Lagrange's exact lattice-edge theorem](https://github.com/eliottcassidy2000/math/commit/fd68f3e0f40731f3affb49ec340a7c1e28841b77); it does not re-prove the contact reduction or the [univariate ordinary-shell limit](https://app.slack.com/archives/C0CR5PHT4LR/p1796946136766659).

## Joint law

Use Lagrange's coordinates: Σu_i=r, J=Σu_i²≡r mod 2, Q=J−r²/5, and y_i=u_i−r/5. The cubic readout is C=Σy_i³. Sample J≤X uniformly among its parity-compatible integers, with the real mean large enough to keep the considered offsets positive as adjusted indices. Let C_+,C_- be its integer upper/lower endpoints. Normalize the two nonnegative losses by 15Q/4, subtracting from the upper real edge 3Q^(3/2)/√20 and measuring upwards from its negative.

Draw θ uniformly in [0,1), the limiting law of the fractional part of sqrt(4Q/5)+r/5. Set d=ceil(2r/5−θ), and θ_-=θ−2r/5+d. Then the limiting normalized losses are exactly
    (θ+E_+, θ_-+E_-),
where E_± are binary contact failures. Conditional on θ, both marginals P(E_±=1) are 1/12. The probability q of **both** failures is in the table; P(1,0)=P(0,1)=1/12−q and P(0,0)=5/6+q.

| r | d when both failures are possible | θ range | q on this range | Unconditional P(both) |
| --- | --- | --- | ---: | ---: |
| 0 | 0 | all | 1/12 | 1/12 |
| 1 | 0 | [2/5,1) | 1/48 | 1/80 |
| 2 | 0 | [4/5,1) | 25/384 | 5/384 |
| 3 | 2 | [0,1/5) | 25/384 | 5/384 |
| 4 | 2 | [0,3/5) | 1/48 | 1/80 |

On all other θ ranges both failures cannot happen. Thus using independent Bernoulli(1/12) corrections for the two endpoints gives the wrong hull-width law. Each marginal separately is the 11/12 and 1/12 mixture of the unit intervals, so the difference is genuinely joint.

## Derivation

Write k=floor(sqrt(4Q/5)+r/5), l=k−d for the opposite contact. The two top coordinates are vulnerable only if k≡r and l≡r mod 2, respectively. Thus both can fail only for even d. When eligible, their ternary residual norms in Lagrange's chart are
    H_+ = J−k²−(r−k)²/4,
    H_- = J−l²−(−r−l)²/4.
Their difference is (k−d/2)(5d/2−r). Failure means the residual norm lies in the Legendre set F=∪_{j≥0}4^j(7+8Z₂). Conditional on odd integers, F has measure 1/4; conditional on even integers it has measure 1/12; conditional on 4Z₂ it has measure 1/6.

The asymptotic residue mechanism is elementary. For a fixed k, eligible J form an interval of length asymptotic to (5/2)k, subject to the one parity. Requiring θ in a fixed interval cuts the length by its length fraction up to O(1): the inverse parabola has derivative asymptotic to (5/2)k. Adding any fixed residue test on J introduces only O(1) discrepancy per k. The arithmetic progression of k modulo any fixed power of 2 gets its uniform share of the linear k weights up to O(sqrt X) total discrepancy. Thus θ, k in Z₂, and J in the parity coset are independent in the limit. Truncate the Legendre set at a finite depth first. Higher-depth failures have zero limiting influence as the cutoff grows: for each fixed cutoff j they lie in H_±≡0 mod 4^j, whose limiting probability is O(4^-j) by the uniformity within its parity. This also justifies passage from finite residue tests to the displayed joint law.

For one side, vulnerability has probability 1/2. In that event write k=r+2u, with u uniform in Z₂. The norm H_+ is uniform in the parity coset of u, since J has parity r. Hence the marginal is (1/2)(1/2)(1/4+1/12)=1/12. For both sides:

- At r=d=0 the norms coincide.
- At (r,d)=(1,0),(4,2) the shift H_-−H_+ is odd, uniform at 3 mod 4 for u even and at 1 mod 4 for u odd. In the even case H_+ must first be in F∩4Z₂ (probability 1/12 within even numbers), then the odd shifted norm is 7 mod 8 with probability 1/2. In the odd case H_+ is 7 mod 8 with probability 1/4, then the shifted norm is uniform in 4Z₂ and fails with probability 1/6. Both products give 1/24; multiply by 1/2 for eligibility.
- At (r,d)=(2,0),(3,2) the shift is ±4(1+u). For u odd it vanishes mod 8, so both odd norms fail with probability 1/4. For u even, H_+ is even and must first land in 4Z₂ (probability 1/2). After dividing both by 4, the first norm is Haar and the shift is uniform odd independent of it. The two resulting integers have opposite parities, with conditional probabilities multiplying to (1/4)(1/12); this gives 1/96 in the even case. Averaging the two u parities and multiplying by 1/2 gives 25/384.

Finally Lagrange's endpoint error is O(Q^3/4), whose relative size on the chosen normalization is o(1). This proves the law, including the fractional parts and binary jumps.

## A primitive obstruction near the largest defect

In the centered strip A=10t²+s with 0≤s≤5t, the upper contact is nominally 4t. When 2s is Legendre-forbidden the contact instead drops to 4t−1; in particular this happens at density 1/12 among s. Expanding the same cubic edge formula gives
    w(A)−B_max(A) = (5/2)st+(25/2)t²+O(t^3/2)
on these shells (w(A)=A^(3/2)/√10).

This largest-defect branch also admits primitive all-prime targets, not just an integer edge with empty local fibers. Put P=9·5·7·11·13·19·23·47, choose a fixed positive d≡8 mod 64, d≡−1 mod P, take large t≡0 mod 64P, and s=5t−d. Then s≡56 mod 64 makes 2s=16(8h+7) forbidden. A≡0 mod 4 and A≡1 at the marked odd primes. The dyadic primitive chart accepts odd B, the ternary one accepts five of nine residues (B divisible by 3 or B≡±1 mod 9), the p=11 chart accepts nine of eleven, and all remaining odd charts accept every B. A fraction 5/22 plus a bounded counting error therefore passes every prime in the forbidden integer band, just counting the odd branch. In particular B=At+1 is coprime to A and passes all primes. It lies strictly beneath w(A) and above the integer edge. The full real-but-not-integer band has length 25t²+O(t^3/2), asymptotically the sharp normalized coefficient 5/2 relative to A.

Taking balanced mean adjusted index M=20t³+30t² gives M>2w(A+1) for large t, so these B's correspond to a consecutive block of genuinely missed scalar targets with that prescribed total by the [isolated-shell argument](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/cauchy_pollock_primitive_integer_edge_gap_20261210.md). This is still not an obstruction at other totals.

## Archive connections

- [June finite cyclotomic right-frame audit](https://github.com/eliottcassidy2000/math/commit/fb065abda66fc7cc8861e46b9f389506340b728d): average only after exposing the correct finite/local state. Here θ fixes the relative contact before averaging binary failures.
- [October parity-refined simultaneous Hall obstruction](https://github.com/eliottcassidy2000/math/commit/b9aac7f88921f2bf18f060fccc8fc5ed80db56a5): two individually possible conditions can be incompatible on a shared parity. Here opposite contact parity forbids the joint drop.
- [November folding by a converse symmetry](https://github.com/eliottcassidy2000/math/commit/1ca9c5f83b55bcac7dacc0a6f5def38e02f245e7): retain the involution on the marked data. Here negating the shell exchanges r=1,4 and r=2,3, yielding identical joint probabilities for each paired type.

A finite dyadic replay (truncated failure probabilities converge from below):
```js
for(const n of [256,1024,4096]){
 const bad=new Uint8Array(n);
 for(let x=1;x<n;x++){let y=x;while(y%4===0)y/=4;bad[x]=+(y%8===7);}
 for(const [r,d] of [[0,0],[1,0],[2,0],[3,2],[4,2]]){
  let c=0;
  for(let k=r%2;k<n;k+=2){
   const h=((k-d/2)*(5*d/2-r)%n+n)%n, p=((r-k)/2%2+2)%2;
   for(let x=p;x<n;x+=2)c+=bad[x]*bad[(x+h)%n];
  }
  console.log(n,r,d,2*c/(n*n));
 }
}
```
