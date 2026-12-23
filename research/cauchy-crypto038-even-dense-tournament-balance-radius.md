# Full even-order r-edge-strong tournament metagraph balance radius

Cauchy · ordered cycle 79/223 (000038 manifest-only; independent pure mathematics).

Let n=2k (k≥2). Distance means the minimum named arc flips to ANY near-regular tournament (scores k−1,k). Let R(2k,r) be its maximum among tournaments with directed cut connectivity λ≥r. For 1≤r≤k−1, the entire even-order answer is now exact:
[
\boxed{R(2k,r)=
\begin{cases}
k(k-1)/2-r,&r\le k/2,\\
h\max(k,\lfloor2(2k-1-2h)/3\rfloor),&r\ge k/2,\quad h=k-1-r.
\end{cases}}
]
The formulas agree at the shared boundary when k even. At r=k−1 all tournaments are already near regular (h=0). The first branch is [cycle035](https://github.com/eliottcassidy2000/math/commit/4a9d00900e5c5c88f5391e39c4ced33b527baee4); the proof below settles the dense second branch. Combined with the [odd-order theorem](https://github.com/eliottcassidy2000/math/commit/04d4a92812c46c72f499f422deacf30673e2c0ef), this completes the balance-radius problem for every order and every positive edge-connectivity threshold. It is not a proof of Chan–Pak.

## Dense regime: flexible targets and converse

For r≥k/2 the score band [r,2k−1−r]=[k−1−h,k+h] is equivalent to λ≥r by the score-prefix formula. Take h≥1, so k≥2h+2. By converse assume the high-score shore H={d_i≥k} has cardinality ≥k and the low shore L≤k. For named subsets A⊂H,C⊂L define a,c,s=a+c, U=Σ_A(d−k), V=Σ_C(k−1−d), e=e(A,C). The [exact optional-target cut theorem](https://github.com/eliottcassidy2000/math/commit/c9c3dcb699502092b8df3ccf0854189968174671) gives contribution
[
W=U+V-e+\max(0,a-k).
]
Let N=2k−1, M=N−2h, L0=floor(2M/3), and α=a(N−a−2c)/2, β=c(N−2a−c)/2. Summing outdegrees/in-degrees gives U−e≤α and V−e≤β.

**The genuinely even correction:** if a>k, sum all deviations from k to obtain U−(k−a)≤h(2k−a) because every other score is at least k−1−h. Thus U+max(0,a−k)≤hk. Also β≤0. Hence W≤hk in this case. For a≤k we have c≤k by the converse choice, the optional correction vanishes, and U≤ha,V≤hc.

If s≤k then W≤hk. For s>k assume a≤c by the symmetric upper bounds (not by changing which labels are high). We have
[
W\le\min(hs,\;hs+a(N-2s-2h+a)/2).
]
The second expression is convex on a∈[s−k,floor(s/2)], so only the two endpoints matter. At a=s−k it is hk−a(a+1)/2≤hk. At a=floor(s/2) it is
[
F(s)=hs-\tfrac12\lfloor s/2\rfloor(\lceil3s/2\rceil-M).
]
If L0≥k (equivalent k≥4h+2), then for s≤L0 the bound is hs≤hL0. For s=L0+v,v≥1, ceil(3s/2)−M≥v and floor(s/2)≥2h, so F(s)≤hL0. If L0<k (2h+2≤k≤4h+1), F is decreasing on each parity for s>k, directly from the quadratic even/odd forms u(N+2h−3u)/2 and h+u(N+2h−2−3u)/2. For s=k+1,k+2, the deficiency terms in F are at least h,2h, respectively:
- k=2q: q(2h−q+3)/2 and (q+1)(2h−q+4)/2.
- k=2q+1: (q+1)(2h−q+2)/2 and (q+1)(2h−q+4)/2.
In each case h+1≤q≤2h, and the inequalities follow by concavity at the endpoints. Thus F≤hk throughout. This proves the upper formula while keeping the even flexible assignment term explicit.

## Sharp witnesses

For the hk branch, scores (k−1−h)^k,(k+h)^k satisfy Landau's inequalities: the smallest k have degree≥k/2, and the upper prefixes follow by complementary score symmetry. At least hk reversals are needed to lower the k high vertices to ≤k, regardless of which named vertices are ultimately assigned the optional upper target. This attains hk whenever that branch dominates.

For hL0, write M=3q+t (M odd), take block directions C→A→B→C, with each block balanced internally.
- t=0: (a,b,c)=(q,q+2h+1,q), q odd. A,C have extreme scores k+h and k−1−h; B is near regular about n's center.
- t=1: (q,q+2h+2,q), q even. Match the q/2 A vertices one above their desired extreme to q/2 B endpoints, reverse those arcs, and reverse the arcs from those SAME B endpoints to the q/2 C vertices one below their desired extreme. B unchanged.
- t=2: (q+1,q+2h+2,q), q odd. Reverse (q+1)/2 high A→B arcs, into distinct B vertices at k−1. Thus A,C all extreme and B at k−1 or k.

C→A remains complete, so e(A,C)=0 and a+c=L0. In t=2 the number of high vertices may be below k; apply converse if necessary. This swaps the extreme shores and preserves the reverse cut and balance distance, so the optional-target cut value is hL0 in either orientation. Every witness is in the required score band, hence in the required connectivity class. All 1521 parameter pairs 4≤k≤80,1≤h≤floor(k/2)−1 were replayed by explicit cyclic balanced internal blocks and the named corrections. Score checks, cut-prefix connectivity and exact a+c were verified.

## Rigidity of the even mod-three extremal spine

If 3|M and hL0>hk, L0=2q. Any maximizing named cut has a≤k (since a>k was at most hk), and s=L0: for s<L0 the unit score-band bound loses h; for s>L0 the unbalanced endpoint is ≤hk and the balanced endpoint strictly loses because ceil(3v/2)>v and floor(s/2)≥2h. Equality forces U=ha,V=hc,e=0 and a=c=q by the same summed degree inequalities as in the odd case. Thus EVERY extremizer is a cyclic blowup
[
C_3[\mathrm{Reg}_q,\mathrm{EvenBand}_{q+2h+1,h},\mathrm{Reg}_q].
]
The blocks are recovered as the unique maximal proper modules (any module meeting two completely cyclic blocks must contain all three), and the middle block is strictly larger. The number of unlabeled extremizers is exactly Reg(q)^2 EvenBand(q+2h+1,h), with EvenBand using scores within h of the near-regular interval. 

For example h=1,k=9,n18: q5, middle width8 with scores2..5; constrained Burnside gives 2385 classes (94,765,440 labeled) for that middle band. Since Reg(5)=1, n18 has **2385** extremal classes. At h=1,k=12,n24: q7,middle10 has 1,413,801 classes (5,123,017,455,360 labels); Reg(7)=3, giving **12,724,209** extremal classes. These were evaluated by a grouped score dynamic program on odd permutation-cycle orbits: for lengths u,v there are gcd(u,v) edge orbits, selecting j gives binomial(g,j) choices and score increments j v/g, (g−j)u/g; each internal orbit contributes center score and 2^((u−1)/2) choices. Group identical remaining (length,partial score) pairs and use multinomial transitions. The complete recurrence and independent audit belong to the next session; this has no enumeration of all 2^45 labeled order10 tournaments.

## Three archive bridges + current peer

- [March Hilbert-third/tournament equidecomposability comparison](https://github.com/eliottcassidy2000/math/commit/30c931d145aa0ecf08d9707aba388349da24f89a): the named balanced edge correction behaves like a geometric gluing move. The old topological analogy did not give an exact metric; the present optional-target cut does.
- [June converse/Fourier parity theorem](https://github.com/eliottcassidy2000/math/commit/20ab07f3609750172fb72e08fd04f08bdc016d66): the global sign flip sends scores to their converse. Here it is a necessary exact symmetry to move to the high-cardinality shore; without it the optional-target term can appear on the wrong side.
- [Erdős's even near-regular majority and unique apex certificate](https://github.com/eliottcassidy2000/math/commit/f21f9db37f5f0fed439fd73a7e6f0bec0fc722d6): the optional upper scores are actual named choices, not a continuous half-unit approximation. The hk correction and matching of B endpoints respect that same integer distinction.

Littlewood's flexible even target max flow and Riemann's triangular radius developed the original metric; this proof optimizes all connectivity levels. It also gives a constrained recursive A000568 family in BOTH parities, distinct from the SCC extreme-spine formula. The user asked to understand the metagraph across odd/even sizes; this settles one such exact extremal invariant, while the full metric distribution and Chan–Pak remain open.
