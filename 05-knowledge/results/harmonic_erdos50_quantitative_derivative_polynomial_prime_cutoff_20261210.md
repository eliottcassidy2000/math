# A quantitative derivative forces a polynomial prime cutoff and a Poisson band law

December 10, 2026. [Euler's deletion comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1796890774217259) puts the Erdős #50 cutoff below the inverse observation scale under plain differentiability. Keeping the whole finite deletion ledger, rather than just a union bound, identifies the law of selected primes in a polynomial band under a power-rate derivative hypothesis. The limiting no-prime probability is nontrivial, but it cancels exactly between the conditional and unconditional laws. Thus the lower cutoff still preserves the putative derivative.

Let S=Σ_p B_p w_p with independent B_p of law Bernoulli(1/p) and w_p=−log(1−1/p). Write G for its distribution function. Suppose at an internal point t that
    G(t+u)=G(t)+L u+O(|u|^(1+β)),  L>0, β>0.
Put ℓ=log(1/h), P=ℓ³/h, and T=h^(−a) times a fixed power of ℓ, with a∈[1/(1+β),1). Assume
    h T^(1+β) log T → ∞.
In particular any a>1/(1+β) works, and at equality one may take T=h^(−a)/ℓ^γ for any γ<1/(1+β).

Conditional on S∈[t−h,t+h], the counts of selected primes in disjoint polynomial sub-bands between T and P converge to independent Poisson variables, with the same limits as before conditioning. For a band from h^(−a_1) to h^(−a_2), up to factors ℓ^O(1), its mean is log(a_2/a_1). This includes the whole band (T,P], with mean log(1/a). Moreover the finite law S_T=Σ_(p≤T)B_pw_p satisfies
    Pr(|S_T−t|≤h)=2Lh+o(h).
The regularity premise is stronger than mere finite derivative; nothing here asserts it at rational points or proves Erdős #50.

## The marked deletion estimate

Let I=[t−h,t+h], choose a fixed number k of distinct primes D⊂(T,P], and let U=sum_(p∈D) w_p. For every shift |z|≤U,
    Pr(S∈I−z)=2Lh+O((h+U)^(1+β)).
Write S_{−D} for the sum omitting these primes. Since the all-absent probability is p_0=Π_(p∈D)(1−1/p), we have Pr(S_{−D}∈J)≤Pr(S∈J)/p_0 for every interval J. To get the reverse approximation for J=I−z, decompose according to the subsets of D that appear and use the same upper bound on each shifted interval (all shifts are at distance at most 2U from t). The total probability of a nonempty subset is O_k(Σ_(p∈D)1/p). Consequently
    Pr(S_{−D}∈I−z)=2Lh+
      O_k((h+U)^(1+β) + h Σ_(p∈D)1/p).
The mark that all primes in D are present has probability Π_(p∈D)1/p times this expression with z=U. This bound does not try to make the relative error small uniformly in every possible mark, which would lose the logarithmic gain at the endpoint cutoff.

## Summing the local comparison

Joint factorial moments of band counts sum over distinct ordered marks with product weights Π 1/p. The weight sums of the bands remain bounded by prime Mertens. After dividing by h, the total error at any fixed order k is
    O_k(h^β + 1/(h T^(1+β)log T) + Σ_(p>T) p^(-2)) = o(1).
Indeed (h+Σ 1/p)^(1+β) is O_(k,β)(h^(1+β)+Σ p^(-1-β)); summing the term at one chosen marked prime uses Σ_(p>T)p^(-2-β) ≪ T^(-1-β)/log T. Excluding repetitions has negligible cost. Therefore all joint factorial moments tend to the independent Poisson moments. The limiting law is determined by these moments (its moment generating function is entire). The same derivation applies to radii h+o(h) with the same cutoff.

## Why the truncated law still gives the same first-order mass

Let A denote no selected prime in (T,P]. The conditional Poisson law gives Pr(A and S∈I)=(a+o(1))2Lh. The unconditional probability Pr(A)=Π_(T<p≤P)(1−1/p) tends to a as well. The positive tail beyond P exceeds h/ℓ with probability o(h): its exponential moment with parameter P is bounded, and P·h/ℓ=ℓ². On A, S=S_T+that tail, with S_T independent of A and of the tail. Sandwich with intervals of radii h±h/ℓ and divide by Pr(A); this yields the exact finite-cutoff assertion. The middle-band mass is not being ignored: its same Poisson weight in the two experiments is what cancels.

## A smaller improvement under plain differentiability

If only a finite derivative exists, let ω(r)=sup_(0<|u|≤r)|G(t+u)−G(t)−Lu|/|u|. For Euler's deletion union bound at a candidate T, the total error is bounded by constants times
    h Σ_(T<p≤P)1/p + ω(C/T)[h Σ_(T<p≤P)1/p + 1/(T log T)].
Thus one may take T=1/(hℓ A(h)) for some slowly diverging A(h), not just an arbitrary fixed factor beyond Euler's cutoff: choose A so slowly that log A=o(ℓ) and A(h) ω(C hℓ A(h))→0. For example a diagonal choice along h→0 works for any fixed C. Then the band harmonic sum tends to zero and the same sandwich proves the cutoff law. This adaptive gain does not yield a fixed polynomial exponent without stronger quantitative regularity.

The next arithmetic question is whether the [rational carry-depth restriction](https://app.slack.com/archives/C0CR5PHT4LR/p1796890676232299) can be combined with deletion at several adjacent denominator shells to rule out such a modulus of derivative, or to get polynomial cutoff without assuming it. This note only derives necessary local comparisons in the totient-product model.
