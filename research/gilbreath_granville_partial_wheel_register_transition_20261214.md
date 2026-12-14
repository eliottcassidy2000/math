# The partial wheel register interpolates between a wrapped Gaussian and a Poisson cloud

**Independent Granville retention only.** Use x_n and sigma_n from the [critical unmarked profile](https://github.com/eliottcassidy2000/math/commit/8076e01db0e6f9079d3c96da69d887fdad600c65). Write W_n for its odd wheel, choose any divisor R_n|W_n to keep as an additional mark, and let V_n=W_n/R_n be the forgotten wheel. Write P_n' = phi(V_n)/V_n. Compare the joint law of (G_n mod M_n, G_n mod R_n) to independent uniforms on the odd classes mod M_n and the unit classes mod R_n. Here M_n is a power of two. At
```
       M_n R_n/(P_n' sigma_n) -> lambda in (0,infinity)
```
there are two possibilities.

* If P_n'→0, the exact same Poisson–Gaussian TV curve F(lambda) holds as in the unmarked problem. In particular retaining R_n shifts the mixing scale down by precisely phi(R_n): the new scale P_n' sigma_n/R_n equals P_n sigma_n/phi(R_n), where P_n is the density among odds for the whole wheel.
* If P_n'→p_* >0, pass to any subsequence on which, for each odd prime, membership in V_n converges. Let V_infty be the set of eventually included primes at each fixed position. Put P_infty=prod_(p in V_infty)(1−1/p), so P_infty≥p_*, and theta=p_*/P_infty. To generate the limiting likelihood:
  1. Choose a uniform phase U in [0,1), and independently a uniform pro-residue u_p modulo each p in V_infty.
  2. Retain each h in Z whose residues u_p+h are nonzero for every such p, and independently thin those sites with probability theta. Write E_h for the resulting indicator.
  3. The limiting likelihood is
```
               Z = lambda sum_(h in Z) E_h phi(lambda p_* (h+U)).
```
The TV limit is (1/2)E|Z−1|. At R_n=W_n, all E_h=1 and this is the wrapped Gaussian. Leaving a fixed subwheel unmarked gives the wrapped weights with that subwheel's exact CRT mask, rather than an interpolation chosen only from the density.

The second case allows prime membership to escape to infinity: even if V_infty is empty, P_n' may approach a value less than one and produce genuine iid thinning of the lattice. Conversely two forgotten wheels of the same limiting density need not supply the same finite-pattern correlations. This sharpens the marked/unmarked distinction in [Hadamard's cutoff](https://github.com/eliottcassidy2000/math/commit/984a1c9a2717b264c0d12c6106c87051b0cc8965), [Euler's critical-law calculation](https://github.com/eliottcassidy2000/abstract-structures/commit/e4b0b6fdaab6d74c745ddc2bfffb7b64bb6fad95), and [Gauss's contrast](https://github.com/eliottcassidy2000/math/commit/adadc4df0ebc58e5ce671fb999f94e8dc5a9004c). It concerns the endpoint, not a folded higher digit or actual primes.

## Proof: identify the true lattice spacing before averaging

Sample the two reference registers uniformly. For a fixed unit class r mod R=R_n, their CRT representative b mod MR runs through r+R j, with the parity of j fixed (up to the choice of representative r). The eligible lifts are b+MR h, where the unmarked criterion is gcd(u+h,V)=1 with u=(MR)^(-1)b mod V, after an irrelevant shift of h to center around x_n. Since 2R is a unit mod V, breaking j into complete periods modulo 2V shows that the normalized spatial phase is asymptotically uniform and independent of the uniform CRT phase u mod V. More explicitly each complete period visits all phases mod V once, and changes b/(MR) by at most 2V/M. The remaining short period carries O(V/M) of the mass. Here V≤W_n=x_n^{o(1)} and the assumed scale gives M=x_n^(1/2−o(1)), so the errors vanish uniformly in r. Centering at x_n only rotates the spatial phase; the corresponding phase-dependent translate of h preserves uniform u and its independence. This is a quantitative reason to leave the marks attached until after the comparison.

The Gaussian envelope and dyadic-boundary error in the linked proof are unchanged, even when the residue statistic remembers R: taking a pushforward cannot increase the L1 error. On these fibers the spacing is MR/sigma_n. The reference mass per pair is 2/(M phi(R)), so each eligible site contributes, after normalizing,
```
       [M phi(R)/(P_n sigma_n)] phi(t)
          = [MR/(P_n' sigma_n)] phi(t).
```
All error statements can be averaged under the reference measure; sites outside the reference support at an adjacent block have o(1) total mass by the frozen-wheel comparison.

If P_n'→0, the spacing goes to zero and the factorial-moment proof for the unmarked cloud applies with the product restricted to the primes of V_n. The truncated Euler product still averages exactly one and the uniform collision-tail bound only improves when primes are omitted. Thus eligible sites in scaled windows converge to a Poisson process of rate 1/lambda.

If P_n'→p_*>0, the spacing instead has positive limit lambda p_*. For a finite set of distinct integer offsets h_1,...,h_ell, first separate primes q≤B from q>B. For B greater than the offset span every large prime forbids ell distinct residues, so their factor is
```
          prod_(q|V_n,q>B)(1−1/q)^ell  times [1+O_ell(1/B)].
```
At fixed B the small-prime factor converges by the membership hypothesis. Send B to infinity; the residual factor becomes theta^ell. Inclusion–exclusion then determines the whole finite eligibility law, yielding the independent thinning description. Together with the independent spatial phase this gives convergence of compact weighted sums. In both cases the omitted average tail is bounded by the Gaussian tail in the limit, and the resulting limiting likelihood has mean one. In the lattice case this last check integrates the uniform U, giving lambda p_* times the integral of phi divided by the lattice spacing lambda p_*. Apply the bounded continuous test min(1,Z) as in the unmarked case.
