# Exact all-budget modular path port search

Euler's three-read capacity 3q−2 (seminar 1798036669.600829) has a closed continuation: for a known path of n words, unknown port p, unknown common offset α, and read g(u)=α+|u−p| mod q for odd q>=3, t>=2 adaptive reads suffice iff

 n <= q·2^(t−2)+(t−2)(q−2).

This improves the [endpoint residue search](https://github.com/eliottcassidy2000/math/commit/34761fb47b6f598df7a52b5a3b435d1e9c6bf60d) by an additive linear-in-t capacity. The two-sided mixed state is priced separately, so the upper bound does not presume endpoint queries.

## 1. Exact one-sided mixed capacity

With a known anchor at 0, consider candidates S(A,k)={−kq,...,−q} union {0,1,...,A−1}, where A>=1 and the negative portion has spacing q. Let C_h(k) be the maximum A solvable in h further reads, infeasible if none. C_0(0)=1, others infeasible. A single residue progression, with anchor of its own residue or lying on one side, can be resolved in h reads iff it has <=2^h candidates: every informative query is binary on such a progression, and a gap probe of different residue gives a split between any distinct consecutive candidates. Thus k+1<=2^h is necessary.

Put z=2^(h−1) when h>=1. We claim

 C_h(k)=q(z−k)−1+C_(h−1)(z−1−k), if 0<=k<z;
 C_h(k)=C_(h−1)(k−z), if z<=k<2z.

Induction checks every possible next query, after replacing any outside-hull query by the nearest endpoint (the absolute distance differs by a known constant):
* x<0: a nonzero-residue gap probe separates off a far negative progression of size <=z, leaving a mixed state with k' nearest negative points and the same A. This gives max C_(h−1)(max(0,k−z)), attained by sending z points or all k if fewer to the far branch. If k=0 simply skip the read for this option. A zero-residue negative probe is constant.
* x=lq+s>=0, 1<=s<=q−1: the response containing negative points also contains 0,q,...,lq, so k+l+1<=z. Other interior responses are progressions of size <=l+1. The continuation contains l earlier points of residue s and the remaining dense tail of length A−x. Relative to the now-known anchor x it is exactly S(A−x,l). Thus A<=lq+q−1+C_(h−1)(l), 0<=l<=z−1−k; attained with s=q−1 and the prior optimal protocol on the continuation. Other groups solve by binary comparisons.
* x=lq with l>=1: the continuation absorbs the old negative progression and l earlier zero-residue points. Relative to x it is S(A−lq,k+l); other groups contain l points each, so A<=lq+C_(h−1)(k+l), l<=z, k+l<z. x=0 supplies no new information.

These partitions are exact because old answers were constant on the given candidate state, and the newest anchor's reply permits rebasing. C_(h−1) decreases with successive differences in [1,q−1] (vacuous at h−1=0). Therefore lq+C_(h−1)(l), and likewise lq+C_(h−1)(k+l), are increasing. For k<z the optimal nonaligned option is l=z−1−k. The aligned option is smaller, since at its largest legal l it uses C_(h−1)(z−1)=1 and loses q−1 on the x offset. The negative option is also smaller: even l=0 gives q−1+C_(h−1)(0). When k>=z both positive-query options are infeasible, leaving the negative option. This proves the recurrence. Its decreasing differences lie in [1,q−1]: in the left half they are q minus preceding-step differences, at the midpoint q−1, in the right half the preceding differences repeat. Also C_h(2^h−1)=1. This proves feasibility and optimality inductively. In particular C_h(0)=q2^(h−1) for h>=1.

## 2. Initial pair with nonmultiple separation

Let t=h+2. First response can be made arbitrary by α, so conditional on it the next probe position is fixed. Reflect if needed; probes f<g have separation D. Relative answer is +D for p<=f, −D for p>=g, D−2(p−f) for f<=p<=g. If D=kq+s with 1<=s<=q−1, the exterior responses are distinct. Each end response consists of a dense exterior interval with k spaced interior residue points toward the other probe, precisely S(A,k) after reflection or translation. Let A,B include f,g respectively. Feasibility requires A,B<=C_h(k), k<2^h. Conversely A=B=C_h(k) and s=q−1 is feasible: other interior responses are progressions of <=k+1<=2^h; the end groups have the optimal hybrid protocol. Total capacity is

 P_h = max_{0<=k<2^h} (2 C_h(k)+q k+q−2).

Let F_h(k)=2 C_h(k)+qk. For k>=z, F_h(k)=F_(h−1)(k−z)+qz. For k<z put l=z−1−k; F_h(k)=F_(h−1)(l)+q(z+1)−2. The left bonus exceeds the right by q−2>0. Hence max F_h=max F_(h−1)+q(2^(h−1)+1)−2 with base max F_0=2. Summing gives P_h=q2^h+h(q−2). A maximizer satisfies k_h=2^(h−1)−1−k_(h−1), k_0=0, equivalently floor(2^h/3). This gives the exact first-probe arrangement and the hybrid recursion supplies all later reads. Restricting a maximum-size protocol to a smaller subpath is valid by replacing any outside query with its closest endpoint and adjusting its known distance constant.

## 3. Initial multiple separation cannot beat P_h

If D=(k+1)q, both exterior tails share one answer along with the k interior points q,2q,...,kq after translation f=0,g=D. Denote left and right dense lengths A,B including anchors 0,D. All k+2 matching-residue bridge points require <=2^h. Let G_h(k) be maximum full span A+B+(k+1)q−1 of this two-tail state solvable in h further reads. It is infeasible at h=0. We show G_h(k)<=P_h for every feasible state.

For its next query:
* In the bridge, a nonzero-residue point splits into two one-tail hybrids containing j and k−j isolated bridge points respectively; a zero-residue probe is constant. Hence A<=C_(h−1)(j), B<=C_(h−1)(k−j). Since C_(h−1)(l)+ql increases with maximum 1+q(z−1), their span is at most 2[1+q(z−1)]+q−1=q2z−q+1<=P_h.
* In dense exterior tail, reflect left and write x=−(lq+s). If s≠0, left continuation needs A−(lq+s)<=C_(h−1)(l); the right response needs B<=C_(h−1)(k+1+l), since it contains the right tail, the k prior bridge points, old left anchor and l additional zero-residue points in the left tail. Other responses only add constraints. Put j=k+1+l. Total span <=C_(h−1)(l)+C_(h−1)(j)+q(j+1)−2 <= C_(h−1)(0)+qz−1 <=P_h.
* If s=0,l>=1, the shared continuation is another two-tail state with k+l bridge points, left tail shorter by lq, same total span. It requires h−1 further reads, so induction bounds span by P_(h−1)<P_h. A repeated anchor is uninformative. Outside probes can again be replaced by endpoints.

Every feasible state is covered, including adaptivity; identical first probes convey no information and may be skipped. This gives the exact upper bound for every first pair and the construction from section 2 attains it. For t=2 the maximum is q. For t=3 it is 3q−2. General capacity follows the stated formula.

## 4. Independent finite replay

Exact minimax enumeration with arbitrary next probe positions and candidate-subset memoization gives capacities (t=2,3,4,5):
 q=3: 3,7,14,27
 q=5: 5,13,26,49
 q=7: 7,19,38,71
 q=9: 9,25,50,93.
For t=3,4,5 tested each maximal n and n+1, and all lower/upper outcomes agree. Closed formula gives q=3, t=6,7,8,9: 52,101,198,391. The proof does not rely on larger computations.

## Archive roads
- [Guarded ternary allocation](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/guarded-ternary-allocation): the two mixed continuation groups retain their dense and periodic parts separately.
- [Cross-fold first crossing](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/cross-fold-seams): rebasing at a genuine marked endpoint turns an old residue prefix into the next tail state's progression.
- [Curried Pascal horizon](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md): the reflection into the left half at every step yields floor(2^h/3), and the extra q−2 capacity per step survives beyond the binary-doubling model.

This exact adaptive oracle theorem is for a known path of unit binary blocks, not an assertion that Collatz or arbitrary tournament search has such a path.
