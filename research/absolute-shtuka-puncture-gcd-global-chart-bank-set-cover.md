# A global one-deletion chart bank is an exact gcd cover

**PROVED.** Let n≥2 distinct integer labels be a_i, and let chart i omit label i. A bank indexed by B with |B|≥2 infers every chart at every prime, for all report vectors, exactly when

    gcd{|a_i−a_j| : i,j∈B, i≠j} = gcd{|a_i−a_j| : i≠j}.

At a selected prime it suffices that the two gcds have matching valuation there. A single prime always needs at most two charts; a common bank for all primes can require every chart. Furthermore finding a minimum common bank is NP-hard even in this one-dimensional top-coefficient case, with the index given in binary and even for integer raw reports on the constructed instances.

This complements [the fixed-prime anchor theorem](https://github.com/eliottcassidy2000/math/blob/c3664696c127563aa281ab95f6a5c96e76a45a33/research/absolute-shtuka-single-anchor-local-chart-bank.md) and adapts the [common-bank CRT cover](https://github.com/eliottcassidy2000/math/blob/472f3685797fcdc3a1b04555f75c4ce1150adea8/research/absolute-shtuka-simultaneous-chart-cover-crt-np-complete.md) to *overlapping punctures and genuinely all primes*, not just a specified finite prime bank.

## Exact criterion and integer counterreport

Let F be the degree-<n rational interpolant, c its top coefficient, and P_i the monic root product omitting a_i. The puncture interpolant is F−cP_i. For any two omissions P_i−P_j is, up to sign, (a_i−a_j) times the monic product omitting both. If one retained chart passes, checking all retained charts is therefore equivalent to cG_B being integral, where G_B is their gcd; all charts require cG integral. This is the anchored variant of the [cyclic all-punctures obstruction](https://github.com/eliottcassidy2000/math/blob/f701d4dec37bb266ae91f44b38ab2e7ac75c93b3/research/absolute-shtuka-all-punctures-one-hidden-integral-mark.md).

If G_B>G, take F=P_i/G_B for any i∈B. All retained punctures pass, while at least one omitted puncture fails. Its raw values are integers: all vanish except possibly at a_i, and P_i(a_i) contains a factor divisible by G_B from any other retained omission. Locally the same reasoning gives a witness with c a reciprocal of the corresponding power of the local prime. In the rational-report model a single puncture cannot suffice; with already-integral raw values a singleton i suffices globally exactly if |P_i(a_i)|=G, by the same argument applied to cP_i(a_i). In particular this cannot occur when G=1 and n≥4.

## t named primes: sharp max(2,t) rather than t+1

Normalize the labels by a common translation and by G. Each named prime partitions the normalized labels by residue, with at least two classes. A bank succeeds iff it is not monochromatic for any partition.

For any two nontrivial partitions there is a pair separated by both. Pick a,b separated by the first; if they lie together in the second, take c outside that second class. At least one of a,c and b,c is separated in the first, and both are separated in the second. Start with this pair, then add at most one new label for each additional still-monochromatic partition. This yields max(2,t) for t≥1 (or all n labels if smaller). For t≥2 the bound is sharp when n≥t: use congruences assigning one distinct outlier per prime and all others to its majority class, constructed by CRT. Every successful bank must contain each of the t outliers. If n<t, one can force all n labels similarly. At t=1 distinct rational reports require two charts in the worst case.

## The all-prime set-cover reduction

Take a set-cover instance on a nonempty universe, with at least two listed sets and every element covered by some listed set. Give each universe element e a distinct prime p_e and put Q=∏p_e. Introduce two mandatory labels a=0 and b=Q. Introduce a label c_j for every listed set S_j with residue 1 modulo p_e when e∈S_j and 0 otherwise.

Choose two further primes u,v not dividing Q. Modulo u set every c_j≡Q, so 0 is the only outlier. Modulo v set every c_j≡0, so Q is the only outlier. By CRT choose distinct integer representatives satisfying all constraints; adding distinct sufficiently spaced multiples of Quv makes them distinct with polynomial bit length. The full gcd G is 1: it divides the marked difference Q, and every prime factor of Q is broken by some set label.

Any successful bank must contain a,b by the two forcing primes. Once they are present, its gcd divides Q, so **no unspecified prime can impose any extra condition**. At p_e the gcd loses that prime exactly if some chosen set contains e. Thus the minimum is exactly two plus the minimum set-cover size. This reduction concerns the physical number of punctures needed to infer all punctures, not whether the reports themselves admit an integral global lift and not absolute-shtuka descent.

As a tiny example with no designated list of primes needed, the omissions at labels (6,10,15) each have pairwise gcd-gap 4,9,5 respectively; all three together have gcd 1 and no pair does. Each prime individually still allows two omissions. To build arbitrarily large examples requiring all n omissions, assign one separate outlier prime per omitted label and use CRT.

Archive comparison: [repunit CRT columns](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/repunit-crt-columns/archive-notes.md) preserve a named prime column at each test; here the retained difference Q is the extra global certificate that forbids any unnamed column from changing the answer.
