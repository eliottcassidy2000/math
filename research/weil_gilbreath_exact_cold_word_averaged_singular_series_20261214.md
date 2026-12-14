# An exact averaged singular series for a cold prime-gap sign word

Fix k≥3 and any word of k−2 signed full-gap increments, for instance signs times 2 in a cold strip. With first even gap 2t the offsets are h_i(t)=2it+c_i, 0≤i<k, with c_0=c_1=0 and all c_i even. Only keep strictly increasing offsets; this removes at most a fixed initial segment of t. Write ν_p(t) for the number of distinct offsets modulo p, and S(t)=∏_p(1−ν_p(t)/p)/(1−1/p)^k for their ordinary one-variable prime-tuple singular series. Define a local weight by the **number of surviving starting pairs**:
```
L_p = #{(x,t) mod p : all x+h_i(t) are nonzero mod p}
        / [p² (1−1/p)^k].
```
Then, with constants depending on the fixed word,
```
sum_{1≤t≤T, increasing offsets} S(t)
   = T · ∏_p L_p + O((log(2T))^A)
```
for some finite A. More generally fix t≡b mod M for any fixed M: on the right use T/M and replace L_p for p|M by the local factor evaluated at t=b. This is a precise **sieve weight**, not an asymptotic for actual prime tuples or consecutive runs.

For odd p the numerator of L_p is precisely the initial-state count surviving that **one** prescribed word in the [two-residue transfer](https://github.com/eliottcassidy2000/math/blob/1acf2fdf48563df9f5c6b80799603b4f93dc9065/research/gilbreath_cold_sign_word_wheel_transfer_20261214.md): x and x+2t specify the initial pair bijectively. For p=2, L_2=2^(k−1). A positive limit occurs exactly when each local initial-state set is nonempty. It does not mean any global prime occurrence is known. The [existing fixed-length prime upper sieve](https://github.com/eliottcassidy2000/abstract-structures/blob/f3d9db951bec017b2f49c8e76e172a74c0f61db0/abstract-concepts/gilbreath-cold-step-two-consecutive-prime-sieve-tail.md) already uses an order-T bound; this refinement identifies its exact weighted average. The underlying Selberg upper bound can be found in [Lichtman–Teräväinen, Lemma 2.3](https://arxiv.org/abs/2111.08912).

## Proof by divisor expansion, retaining the local count

Put all primes ≤2k, and any primes specified in M, into a fixed periodic part. For p outside that set, write its factor as
```
g_p (1+w_p(t)),  where
g_p=(1−k/p)/(1−1/p)^k,    w_p(t)=(k−ν_p(t))/(p−k).
```
The g_p product converges absolutely. The nonnegative function w_p is O_k(1/p) and supported on the roots of the nonzero product of the differences h_i−h_j, at most D=binom(k,2) residues. The squarefree expansion of ∏(1+w_p(t)) at each valid t stops at divisors of that polynomial value, so all contributing integers m are ≤C T^D. Fix one class of the periodic part and use CRT. For a term indexed by squarefree m, the main average is the product of the local averages of w_p; these are O_k(1/p²). The error in the **sum** on the class is at most C_1^ω(m)/m, because there are at most D^ω(m) supported classes and each class count has error at most one. Summing these errors up to C T^D costs at most a fixed power of log(2T) by the Euler product and Mertens' bound. One can use the larger cutoff max(C T^D,T²); extending the main sum back to the infinite product costs O(1) by multiplying its absolutely convergent tail by m^(1/2). Including the finitely many invalid t in the truncated CRT computation costs O((log(2T))^A) too: at such a t, including polynomial roots, use the pointwise O(C^ω(m)/m) bound for terms in the truncation. Averaging over the fixed periodic classes now leaves their product of local factors by CRT, exactly as claimed.

## Collinearity survives the average

At p>k the k lines x=−2it−c_i have distinct slopes. Let I_p be the sum of multiplicity minus one over their distinct intersection points of multiplicity at least two. The surviving count is p²−kp+I_p. Always I_p≤binom(k,2), with equality exactly when no three lines concur. Apart from finitely many primes, this concurrence pattern is the rational one (test the finitely many 3-by-3 determinants with rows (1,i,c_i)). Thus the pattern, not just k, remains in the limit.

For k=5 compare **+++** and **+−+**. The first c_i=i(i−1) gives no three collinear coefficient points at any p≥5. In the second, even i have c_i=i and odd i have c_i=i−1. Exactly the three even addresses are collinear; their triple replaces three double intersections by multiplicity contribution two. Hence I_p=10 and 9 respectively for every p≥5. At p=3 enumerating x,t gives three surviving initial pairs for +++ and one for +−+, while p=2 agrees. The averaged-weight ratio is exactly
```
3 · ∏_{p≥5} (p²−5p+10)/(p²−5p+9)  > 3.
```
This is a strict distinction between two words of identical length and identical absolute gap increments. It is not an ordering of their frequencies on actual consecutive primes, for which the sieve is only an upper bound.

Inherited sources: [the marked quadratic-ramp centers](https://github.com/eliottcassidy2000/abstract-structures/blob/465b27686de6a130f88fd488e9bf475b74e473be/abstract-concepts/pell-norm-separation-of-opposed-quadratic-charts.md) retain coincidences that a length count discards; [the finite two-label transfer](https://github.com/eliottcassidy2000/math/blob/1acf2fdf48563df9f5c6b80799603b4f93dc9065/research/gilbreath_cold_sign_word_wheel_transfer_20261214.md) keeps the initial phase rather than allowing it to change across signs; [the Pollock marked Richelot chart](https://github.com/eliottcassidy2000/math/blob/c731d01ff7e69f86bb2fca626851bdd39a0879e8/05-knowledge/results/pollock_ogg_richelot_golden_reduction_20261126/README.md) is a separate example where retaining a shared affine parameter is essential to the comparison.
