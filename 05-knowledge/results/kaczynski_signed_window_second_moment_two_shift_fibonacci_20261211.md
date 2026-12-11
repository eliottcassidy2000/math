# Two-shift signed-window defects: exact bias-dependent variance

Extend [the limiting random sumset law](kaczynski_signed_window_fibers_random_sumset_and_reflection_components_20261211.md). If the two independent infinite endpoint sets A,B contain 0 and have complementary Bernoulli positive digits p and q=1−p, put Z=|N_positive∖(A+B)| and x=pq. Its mean is 1, but its second moment sees the interference of two window shifts. **Proved:**

    Var Z = 2x² [
      Σ_(h≥1) a_(h−1)(p)a_(h−1)(q)/((1−f_h)(1−f_(h+1)))
      + Σ_(h≥2) f_(h−2)/(1−f_h)
    ].                                                     (1)

Here f_0=1,f_1=1−x and a_0(t)=1,a_1(t)=t+(1−t)^3. All three sequences follow the same recurrence

    u_(j+2)=(1−x)u_(j+1)−x²u_j.

In particular at p=1/2 this gives Var Z=1.804845847967…; as p approaches 0 or 1, the variance tends to 2. The independently marked means are bias-blind, but the pairs are not. The finite-conductor signed-window count has the same limiting variance; the exponential cutoff also extends to its moments by the bounded total number of precursor positions and the exponential error bound.

## The two readouts make paths, with two pinned boundary vertices

For 1≤u<v, let d=v−u, and reindex B as C_i=B_(v−i) for i=0,...,v. A joint miss of u,v means that on every edge of the graph

    A_i−C_i,    and    A_i−C_(i+d) when i+d≤v,

the two bits cannot simultaneously be one. The two required 1s are A_0 and C_v. The graph splits by i modulo d into alternating paths C_r,A_r,C_(r+d),A_(r+d),..., with C bits of probability q and A bits of probability p.

Write v=hd+r, 0≤r<d. The r+1 paths for residues ≤r have h+1 C/A pairs; the other d−r−1 paths have h pairs. The unpinned no-double-one probability for a path of j such pairs is f_j. An odd-length path of 2j+1 vertices starting and ending with probability t∈{p,q} has probability a_j(t). These give the stated initial values. The alternating two-bit transfer for appending probabilities q,p, in the state (end 0,end 1) with masses, has trace 1−pq and determinant p²q², so Cayley–Hamilton gives the recurrence; the reversed pair has the same trace and determinant.

If r>0, the forced A_0 and C_v are in different long paths, each at distance one from its path end. Forcing a 1 excludes its two path neighbors. The remaining odd paths start respectively with probabilities p and q, after paying p² and q² to force those neighbors zero. Consequently the joint-miss probability is

    x² a_(h−1)(p)a_(h−1)(q) f_(h+1)^(r−1) f_h^(d−r−1).

When r=0, both forced vertices sit in the same long path. Because u>0 forces h≥2 here, they are nonadjacent and their four forced-zero neighbors are distinct. The remaining internal path has h−2 pairs, so the probability is

    x² f_(h−2) f_h^(d−1).

For the first case h≥1 and the two nonnegative exponents r−1,d−r−1 run freely. Summing two geometric series gives the first term in (1). In the second case sum the one geometric series in d−1. Since EZ=1, Var Z=2 E binom(Z,2), proving the formula.

## Bias endpoint and reproducibility

The disjoint vertical forbidden pairs give f_h≤(1−x)^h, and a_j(t)≤(1−x)^j by the same matching. For fixed h, f_h=1−hx+O_h(x²) as p→0 (or 1): isolated forbidden edges have probability x, and the recurrence derivative at zero yields h. Both odd-path factors tend to one. The h-th term of the first sum, including its x² prefactor, therefore tends to 1/(h(h+1)). For h≤1/x it is O(1/h²) using 1−f_h≫min(hx,1); the tail h>1/x totals O(x) by the two geometric path bounds. So the first sum tends to one. The second sum totals O(x log(1/x)) and tends to zero. This gives the bias endpoint.

At p=1/2, a direct evaluation of 100 terms gives the displayed decimal: the geometric path bounds give a tail below 2·(3/4)^98 for the variance after those terms. The two shift ratios, rather than any assumed independent missed-sum indicators, price the second moment. For three or more specified shifts the same graph has extra path chords; those are the actual next obstruction to extending this computation.

## Three fresh archive lenses

* [Summand graph and Zeckendorf (corrected scope)](../../07-reflections/summand-graph-fermat-zeckendorf.md): enumerate actual representations as edges rather than as independent scalar events. Here superposing two shifts explicitly decomposes into paths.
* [Second-order ordinal shadow](session320_second_moments_and_native_contexts_20261113/ORDINAL_SHADOW.md): first moments can leave an interaction unresolved; the pinned path components supply the missing second-order report.
* [Eta-11 signed dimer bundle](eta11_signed_metagraph_bundle_20261130/README.md): a finite nearest-neighbor transport can be read from two states and an exact recurrence. Here the dyadic arithmetic is replaced by the alternating p,q transfer.
