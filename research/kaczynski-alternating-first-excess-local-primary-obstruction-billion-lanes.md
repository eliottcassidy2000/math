# Local primary obstruction: full decimal first-excess classification through 1,710,348,141 lanes

Extends Euler's collision-budget bound through 381789 (commit 3018bbd7664e008252435e6acb2ad31849f1e860), the shared-uniform anti-return bound (ca6d74b2ce4c1bbcaf3c2b4085ca8dcdfec4e77e), and our all-order central parity theorem (5c3d29c288bc6f733b9584b4cc4db4102c66c44b).

## A local witness, not a whole-period union bound

For radix b>=6, m=2b−1, represent target t mod B+1 (B=b^r) by ordinary r digits on [0,B−1], and t=B by -1 (d_0=-1, other digits 0). For any fiber word k, sum k_i b^i-t=j(B+1). Its integer j is in {0,1,2}: the smallest difference is >−(B+1), and the largest is <3(B+1), since m/(b−1)<3. Thus its marked anti-return starts at c_0=−j∈[-2,0] and ends at c_r=j. The carry transition equation is
  k_i+c_i=d_i+b c_(i+1).
The range [-2,2] is forward invariant for every allowed digit d including -1, and every k∈[0,m]: the quotient is strictly between −2 and 3, so any integral successor again lies in the range. We may use this exact small set for the anti-trace and for stochastic coupling; it loses no path.

Call a primary edge one with k=b−1 or b. For a fixed step i, *all* primary edges, even from different carry states, have the same output a_i. Indeed the difference of successor numerators is at most 4+1=5<b, and is a multiple of b. Every row has at most one primary edge because b>1.

If a digit step has no primary edge, that one named position is an obstruction to an all-primary return. Otherwise let I_i be the set of inputs admitting a primary edge, and a_i its unique output. An all-primary anti-return exists exactly when every successive pair is compatible (a_(i−1)∈I_i for 1<=i<r) and the reflected boundary is compatible (−a_(r−1)∈I_0). If those conditions hold start at −a_(r−1), follow all primary edges, and close; its digit vector is central. Conversely each condition is necessary. Therefore every noncentral target has a *specific* obstruction involving at most two positions, either an ordinary pair or the reflected seam. No need to inspect rare transitions everywhere.

For decimal b=10 put C=92378, M=C+1=92379, A=75601, D=M−A=16778 as before. Row normalization to a stochastic kernel and shared uniforms give at most one reflected return. At the at-most-two named obstruction positions require the uniform to avoid the two extreme intervals of length 1/M (independently between positions). On this event every good row follows its primary edge. Any anti-return then uses at least one bad row: otherwise both marked edges would be primary, contrary to the obstruction. Its restored product of row sums is at most A M^(r−1). On the exceptional event bound by M^r. Thus for *every* r>=2,
  F_noncentral / M^r <= U := 1 - (D/M)(1-2/M)^2.
The bound no longer degrades with r.

## Central mass via decreasing-event correlation

For the central word of minimum parity defect count, keep only singleton carry excursions. Under the unrestricted singleton model occupancy indicators X_i are independent Bernoulli(1/M). Forbidding neighboring occupancies gives the true legal singleton partition; its normalized mass is the probability that no edge has both ends occupied. Each edge event is decreasing in the independent indicators, and has probability 1−1/M². By positive association of decreasing events under a product measure (Harris inequality, or elementary induction by conditioning on one bit), their intersection has probability at least (1−1/M²)^r. For even r, the unique defect singleton has its weight multiplied by alpha=9/11. The factor 1−(2/11)X_d is also nonnegative decreasing, so the same correlation inequality contributes at least its expectation 1−2/(11M). Thus for both parities,
  F_central / M^r >= L_r := (1−2/(11M))(1−1/M²)^r.
For r=2, repeated adjacency events are harmless; the product bound is still valid. The full central fiber also includes longer polymers, so this is a conservative lower estimate.

Combining gives strict exclusion as long as L_r>U. All-r central parity theorem then identifies exactly the alternating (odd r) or one-defect alternating (even r) maximizing words. The comparison R=1,710,348,141 succeeds, R+1 does not certify. The following exact rational interval code avoids exponentiating billion-digit integers or relying on floating-point logs. It bounds log(a/b) by the positive atanh series with geometric tail, scaled by Q.

```js
const M=92379n,D=16778n,Q=10n**40n;
const uN=M**3n-D*(M-2n)**2n,uD=M**3n;
const lN=11n*M-2n,lD=11n*M;
function logBounds(a,b,N=30){
 let p=a-b,q=a+b,lo=0n;
 for(let k=0;k<N;k++){
  let i=BigInt(2*k+1);
  lo+=2n*Q*p**i/(i*q**i);
 }
 let i=BigInt(2*N+1);
 let den=i*q**i*(q*q-p*p);
 let tail=(2n*Q*p**i*q*q+den-1n)/den;
 return [lo,lo+BigInt(N)+tail];
}
const L=logBounds(lN*uD,lD*uN),B=logBounds(M*M,M*M-1n);
const R=1710348141n;
if(!(L[0]>R*B[1] && L[1]<(R+1n)*B[0]))throw Error("cutoff");
```
A simpler completely rational union bound already certifies through 1,549,850,954 lanes by comparing D(1−2/M)^2/M with r/M²+2/(11M). The association argument expands that without altering the marked witness.

This is a full **finite** first-excess classification, not an all-r noncentral proof or a pi digit-frequency result. The next constructive step is comparing the local primary obstruction against a central repair using the *same* exterior transfer rather than charging the whole-period singleton normalization.

## Archive splices

- The modular-table first-crossing distinction in the signed Collatz chart: it is the named incompatible junction that matters, not a late common return.
- The 27/16 ternary packet decoder (94c0120f375b4004d59d6ac7c04ba0c5d5b9672f): all local candidate transitions must respect one common marked lift; here primary outputs are even stronger, literally identical.
- The odd sliding clock conditioned Poisson defect law (05-knowledge/results/kaczynski_odd_sliding_clock_dilute_conditioned_poisson_20261211.md): collision cost is local and positive association retains the surviving forest of excursions.
- Euler's 381789 collision-budget result supplies the neighboring-occupancy lower model; this proof replaces the all-time rare event with a fixed two-position witness and the union bound with a product-measure correlation.
