# Phase boundary entropy: growing arc unions and dense deterministic signed rules

2026-12-27. Let beta=log_2 3, delta=beta-1, k=ceil(beta*r), b_j=max(j,floor(beta*j-a)), 0<=a<=1. Replace b_j by i_j=b_j+d_j, d_j in {-1,0,1}, retaining strict increase and j<=i_j<=floor(beta*j). Let x be a positive realization of this k-bit parity word, y=log_2 x, u_j={beta*j-a}.

**Theorem A (a growing number of independent banks).** For m>=1 circular arcs, all edited u_j lying in their union, suppose m<=2^(-40)y^(1/4.27). If the union has total length <=.30 and edits have only the backward direction, or total length <=.189 and either direction is independently allowed, then x actually first descends at k. No separation in odd-rank space is required; final legality is imposed. The zero-edit case follows from the one-arc theorem, with the usual seed1 exception.

**Theorem B (dense deterministic phase rules).** For y>=1000, let d_j=f(u_j) for any common piecewise constant function f:circle->{-1,0,1} with at most floor(y/50) circular change boundaries. Then x actually first descends at k. Here the rule may edit an arbitrarily large fraction of marks, and may be chosen separately for every word; it must have a single value at each phase, not independent choices at every appearance. Count singleton exceptional values as two boundaries (or use half-open intervals). Neither theorem asserts unrestricted Collatz.

## Arithmetic, physical height, and effective discrepancy

Use the [independent positive-coefficient Padé estimate](https://github.com/eliottcassidy2000/math/commit/d020f4eb39009ba606adbc266712f9d7d6e52c28) with K=4.27:
|u_0+u_1 ln2+u_2 ln3|>e^-45 H^-K for H=max(|u_1|,|u_2|)>=2.
For convergents p_i/q_i of delta, q_(i+1)<e^49 q_i^K. Indeed q_(i+1)<1/|q_i delta-p_i| and |p_i+q_i|<=2q_i; the finitely trivial q_i=1 satisfy the same bound. Also q_(i+2)>=2q_i.

For any N consecutive rotation points and union E of m circular arcs of total length tau, prove the uniform upper discrepancy
  #E <= tau N + 2^22 m N^(1-1/K).
A block of q_i points is within circular distance |q_i delta-p_i|<1/q_i of a rotated q_i-grid, so its count in E is <=tau q_i+3m, even with closed endpoints. Decompose N greedily into consecutive convergent blocks of sizes q_i. Multiplicity b_i<=min(N/q_i,e^49 q_i^(K-1)); the second bound follows from the greedy remainder <q_(i+1). Split at t=(N/e^49)^(1/K). With A=e^(49/K) N^(1-1/K), the sum of b_i for q_i<=t is bounded by 2A/(1-2^(-(K-1)))<3A, since every two denominators at least double; for q_i>t it is <4A by the same geometric grouping. Thus at most 7A blocks, and 21e^(49/K)<2^22. This is a direct grid proof; no bounded-partial-quotient assumption. Compare the standard Denjoy-Koksma framework in [Cazeaux et al., Proposition 2.6](https://personal.math.vt.edu/cazeaux/publi/cauchy_born_1d.pdf#page=7).

The [September discrepancy guard](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/collatz_guards_20260921_discrepancy.md) and [signed one-cut height identities](https://github.com/eliottcassidy2000/math/commit/28d8adc9e89b0ba0f600ab6def8fa5e7133375f2) give x<=T^t(x)<16(x+t) for t<k; the proof uses only h_j=beta*j-i_j in [0,3), not separation of edits. A failure at k gives x<2^70 r^5.27. Any actual positive cycle of period q>=2 has minimum <2^65 q^5.27; period1 is impossible. These are the separate carry and literal-state guards.

## Naming a bank by transitions, not by numerical endpoints

Put L=ceil(log_2(64(x+1))), n=ceil(.631(L+2))+1. A length-L physical parity factor beginning at t>=6, away from the terminal boundary, has at most L+3 expanded mechanical baseline patterns (length L+2). Its relevant consecutive odd ranks fit in n slots; extend by virtual consecutive ranks if necessary. Their cyclic phase order is invariant under translating all phases, hence determined by n, regardless of the cut or starting odd rank.

For theorem A, a union of m arcs induces a cyclic binary indicator with <=2m transitions. There are at most 2 sum_{j<=2m} binom(n,j) such indicators. Let H_2 be binary entropy. The standard binomial sum bound <=2^(n H_2(t)) for t=2m/n<=1/2 follows by multiplying the binomial expansion by t^(-tn)(1-t)^(-(1-t)n). Here m<=2^-40 y^(1/K)<=2^-39 n^(1/K), because y<=L and n>.631L. Therefore t<=2^-38 and H_2(t)<=t log_2(e/t)<2^-32. The occupancy bound gives <=(tau+2^-17)n selectable sites. For each bank there are at most 2^(occupancy) backward selections or 3^(occupancy) signed choices. Thus in both variants
  P(L) <= 2(L+3) 2^(.30001 n)
       < 2^(.18931 L + log_2(L+3)+3).
Indeed .30+2^-17+2^-32<.30001 and (.189+2^-17)log_2 3+2^-32<.30001; n<.631L+3.262. Paying for endpoints by n^(2m) would also work at this very small m, but the transition encoding pays entropy directly and is essential for B.

For theorem B no rotation occupancy estimate is needed. Reading the deterministic signed labels around the sorted phases gives at most m<=y/50<=.02L cyclic changes. At most 3 sum_{j<=m} binom(n,j)2^j labels are possible: select initial symbol, boundary positions and next symbol. Thus
 log_2 P(L) <= log_2(3(L+3))+n H_2(.02/.631)+.02L
              < .148 L+log_2(L+3)+3.
For the numeric constants H_2(.02/.631)<.203; more precisely .631 H_2(.02/.631)+.02<.148 and 3.262 H_2(.02/.631)+log_2 3<3. No per-site choice in the rule is allowed, and all illegal edits are simply excluded.

## Actual collision and explicit margins

Suppose failure at k. Write s=log_2 r. Then y<70+5.27s, L<=78+5.27s, L<=y+8. For A the condition m>=1 forces y>=2^(40K)>10^6, hence s>10^6 (indeed y>2^170). For s>=10^6,
 .18931(78+5.27s)+log_2(81+5.27s)+3<s-10,
and for y>=10^6,
 65+5.27[.18931(y+8)+log_2(y+11)+3]<y.
Both follow by evaluating the left-right difference at 10^6 (respective margins >2296 and >2142 before the extra 10) and comparing derivatives. Hence P+L+12<r, P+6<x, and 2^65 P^5.27<x.

For B, y>=1000 implies s>(1000-70)/5.27>176. At s=176,
 .148(78+5.27s)+log_2(81+5.27s)+3 < s-14;
at y=1000,
 65+5.27[.148(y+8)+log_2(y+11)+3] < y-80.
Derivatives preserve both margins as s,y increase. The same three strict inequalities follow. The factor windows at t=6,...,P+6 (use floor of the real upper bound as an integer P) fit before physical time r, avoiding the initial clamp and terminal marks. Their starting states lie in [x,16(x+P+6)) contained in [x,32x) and below 2^L. Two windows have identical length-L parity factors. The parity coding is injective modulo 2^L, so starting states coincide as actual ordinary integers, producing a positive cycle of period q<=P and minimum>=x. This contradicts the cycle bound. Therefore first strict descent is at k, as claimed.

## Scope and crosswalk
The [floating single arc](https://github.com/eliottcassidy2000/math/commit/3fbac8dfe841b49adaca7cf2f8b0f1ff2c73e865) theorem has a much stronger finite-prefix receipt for m=1 at small heights. A is an all-length, height-dependent extension with an enormous explicit seed scale; not an all-height proof for two arcs. The exponent 1/4.27 in the component bound comes from CF denominator growth, while the separate repeat threshold comes from 5.27. B is a different extension with linearly growing phase complexity, allowing dense edits, because there is no independent entropy within a named bank. The earlier [bounded drift entropy obstruction](https://github.com/eliottcassidy2000/math/blob/main/research/euclid-crypto177-collatz-bounded-log-drift-entropy-obstruction.md) concerns infinite balanced orbits; these are finite actual-first-crossing results. [True reserve](https://github.com/eliottcassidy2000/translations/commit/eab59c55de1d3e9aa5f5f0674c42485799c2384d) keeps the arithmetic source gate. For further work: combine deterministic rule boundaries with independently selectable masks; do not charge a deterministic label as if it were a free edit at each site.
