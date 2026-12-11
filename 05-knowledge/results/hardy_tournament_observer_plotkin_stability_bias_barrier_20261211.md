# A ternary packing and bias barrier for robust tournament observers

[Parmenides' one-third ceiling](https://app.slack.com/archives/C0CR5PHT4LR/p1796967227226839) for first-moment observers can be made a finite Plotkin bound with a stability term. There is also an exact obstruction inside the independent-template method of [Kaczynski](kaczynski_tournament_observer_fault_fraction_one_over_two_root_three_20261211.md): even randomizing the common copy bias cannot improve its asymptotic 1/(2√3) guarantee on a transitive parent. The two bounds refer only to scalar first moments, not the full flipped spectra.

## An exact packing constraint on an arbitrary bank

Take a transitive parent on n=2m vertices. For the m disjoint consecutive pairs, the attachment difference d_i=e_(2i−1)−e_(2i) has image under A equal to minus the sum of the two unit coordinates on that pair. Write X_i=(w_(2i−1)+w_(2i))/2∈{−1,0,1} for each observer w. Across H observers form the 2m+1 ternary words 0 and ±X_i, where each X_i is now a length-H word. Any two of these words have Hamming distance at least the actual minimum distance D of the binary attachment report code. For different indices their contrast is Ad for a ternary d supported on the two pairs, hence comes from two allowed binary attachments. For ±X_i the zero pattern of the difference is that of X_i, also physically realizable by d_i. This reasoning even handles repeated words when D=0.

For a given observer, let U count its zero pair-sums. The three symbol populations among the 2m+1 words are 2U+1,m−U,m−U. Put M=2m+1. Counting disagreeing pairs in that coordinate and averaging its square deviations from M/3 gives the exact bound

    D/H ≤ 2M/[3(M−1)] − 6 E[(U−(m−1)/3)²]/[M(M−1)],

where E averages over the bank. Thus for near-optimal distance 2/3−o(1), almost every observer must have U/m=1/3+o(1) on any chosen consecutive matching covering the vertices. With corruptions t, the necessary requirement is 2t<D. This is the finite 1/3+1/(3n) upper bound on the corruption fraction, before the stability penalty.

## Independent template noise cannot close the remaining gap

Suppose a law first chooses a template and a common copy probability r (possibly correlated with that template), then flips signs independently across coordinates with probabilities 1−r. Assume the template satisfies any specified consecutive pair comparison with probability 1−o(1) uniformly as n grows, exactly as under the signed spanning-cycle construction (one uniformly violated edge at most). On a fixed pair whose template signs agree, write x=r(1−r). Its first-moment collision probability is 2x. On two disjoint fixed pairs whose templates both agree internally, select the contrast X_i−X_j or X_i+X_j to align the two template orientations. The aligned collision probability is

    (2x)²+r⁴+(1−r)⁴ = 1−4x+6x².

For a fixed (nonrandom) template orientation on those pairs this is a physical fixed contrast. With a random template the aligned contrast might vary by draw. For the cycle template used in the known bank, however, two adjacent disjoint pairs can be chosen at distance two along the original transitive order. Their four template signs agree except if the unique broken edge lies in that length-three path, which costs O(1/n). The aligned contrast is then the same fixed X_i−X_j independent of the global template sign. More generally the following bound requires that fixed alignment with probability 1−o(1), not just internal agreement.

The largest collision rate is therefore at least max(2E x,1−4E x+6(E x)²)−o(1), by convexity of the four-site expression. On 0≤x≤1/4 the first term increases and the second decreases. The minimum is their intersection, x=(3−√3)/6. Hence this particular independent-common-bias family already meets its own ceiling with Kaczynski's choice. Even blending several common biases cannot raise its guaranteed fraction. A route past 1/(2√3) must change the dependence or the local alignment of the signs, rather than merely optimize one copy parameter.

Together the results bracket the current worst-parent asymptotic first-moment correction radius between 1/(2√3) and 1/3. The packing stability specifies what a design close to the upper endpoint would need to do on consecutive pairs.
