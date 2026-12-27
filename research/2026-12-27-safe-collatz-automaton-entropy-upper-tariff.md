# Universal entropy loss for finite-state safe Collatz languages

Let p=log(2)/log(3)>1/2 and L be the language of binary words satisfying
S_j>=pj at every prefix. Let a deterministic finite-state automaton
recognize an infinite regular sublanguage A of L. Let K be the number
of states after trimming unreachable or non-coaccessible states, and
h(A)=limsup_N (log_2 |A intersect {0,1}^N|)/N.

**Theorem.** There is an absolute c>0 (depending only on p) such that

    h(A) <= h_2(p)-c/(K+1)^2.

In fact, for q_K=min_{1<=b<=K} ceil(pb)/b, one has the simultaneous bound

    h(A) <= min(h_2(q_K), h_2(p)-c/(K+1)^2).

Thus there is a finite-state entropy tariff even if p has unusually
good rational approximations below a given denominator cap. This is
a necessary cost for every deterministic regular safe language, not
only one constructed using a rational-credit strip.

Proof. Every simple cycle in the trimmed graph has mean 1-density >p.
Otherwise traverse a fixed path to the cycle, pump the cycle arbitrarily
often and follow a fixed accepting exit. For negative cycle slope this
produces accepted words whose final count violates L; zero slope is
impossible since p is irrational. Every cycle length is <=K, so its
mean is at least q_K. Removing cycles from any walk of length ell in
the trimmed graph leaves a simple walk of fewer than K edges. It follows
that EVERY graph walk, not just an accepting walk, has

    #ones - p*ell >= -K.

The analogous argument for q_K gives an accepting word count bounded
by the level large-deviation exponent h_2(q_K).

Now use independent Bernoulli(p) letters as a tilted reference measure.
Choose an integer B=ceil(C(K+1)^2), where C is a sufficiently large
fixed constant. There is a fixed epsilon>0 such that
Pr(Bin(B,p)-pB < -K)>=epsilon for every K>=1. For example choose C so that
K/sqrt(B p(1-p))<=1/2; by the usual binomial central limit theorem the
probability is bounded below uniformly for large K. Increase C, or
take the minimum over the finitely many smaller K, to get positive
uniform epsilon. No arithmetic property of p is involved here.

Every accepted word of length N has each of its floor(N/B) disjoint
length-B segments in the trimmed graph, hence each segment's displacement
is >=-K. Under the tilted letters those segment tests are independent,
so Pr_p(A_N)<=(1-epsilon)^floor(N/B). For w in A_N, its final displacement
is nonnegative and

    Pr_p(w)=p^S(1-p)^(N-S)
           =2^(-N h_2(p)) (p/(1-p))^(S-pN)
           >=2^(-N h_2(p)).

Therefore

    |A_N| <= 2^(N h_2(p)) (1-epsilon)^floor(N/B).

Take limsup and obtain the claimed entropy loss with c>0.

## Relation to rational-credit safe strips

The rational strip with slope q=a/b>p, integer credit 0..K, and both
walls killed has the proved lower entropy bound
h_2(q)+log_2 cos(pi b/(K+2)) for K sufficiently large relative to b.
Together the two results give:

* all K-state safe automata lose at least c/K^2 (and also the rational
  minimum-cycle loss);
* the strip construction loses O((q-p)+b^2/K^2) whenever b=o(K);
* optimizing a given supply of one-sided approximations is a genuine
  intermediate problem, rather than merely invoking the denominator
  cap.

The upper proof uses disjoint independent *segments of a tilted
reference word*, not independence of physical Collatz orbit values.
The exact prefix observer, its Hausdorff dimension and irrational
cycle obstruction are in [S306](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session306_relative_isolators_20261113/COLLATZ_LANGUAGE.md).
As in the [covering-depth moment bank](https://github.com/eliottcassidy2000/math/blob/9fd58192a0524fc2cd22cd364c6228e4a65e38d3/01-canon/theorems/THM-406-covering-depth-master-object-factorial-moments-and-spectral-identity.md),
the reference product experiment is only a measure comparison and must
not be mistaken for generated physical independence.

The proof does not exclude positive finite integer seeds following an
infinite safe strip. Any eventual-periodic parity tape there is a negative
rational seed, but positive nonperiodic escape remains open. The entropy
upper bound is about every finite automaton's language, not ordinary
Collatz itself.
