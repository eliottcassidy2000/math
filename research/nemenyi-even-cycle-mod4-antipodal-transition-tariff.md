# Even cycles modulo four: sharp noisy tariffs, weighted noiseless optimum and transition census

Consider all vertices of the unweighted cycle C_(2h), h>=2, as possible targets. A physical probe at any vertex returns its graph distance to target modulo m, plus an unknown common offset. Repeated reads allowed. For e silent lies and f known erasures write D=2e+f+1: the minimum Hamming distance between different target rows, minimized over their relative shift, must be >=D.

## Uniform-distance formula at every modulus

Put Q=m/gcd(m,2), Q>=2. For two targets at cyclic separation d (1<=d<=h), write the integer difference as -d+2j. Its histogram consists of the endpoints j=0,d each occurring h-d+1 times and each intermediate j occurring twice. This follows by traversing the two target-to-antipode ramps and the two constant plateaus. Reduction mod m merges the j values modulo Q.

The largest fiber over all d equals

    max(h, 2(h-Q+1)),

where a negative second term is irrelevant. Indeed d=1 attains h. If Q divides d, the merged endpoint class has size 2(h-d+1)+2(d/Q-1)=2h-2d+2d/Q, maximized at d=Q when Q<=h. If Q does not divide d, a class with one endpoint has at most h-d+1+2 floor(d/Q)<=h (for Q=2, d is odd); a class containing only intermediate sites has at most 2 ceil((d-1)/Q)<=h. Other classes in the divisible case obey the same intermediate bound. Thus uniform one-read-per-site distance is

    d0=min(h,2(Q-1)).

Rotation averaging gives total bank W>=ceil(2h D/d0). Uniform replication attains whenever d0 divides D. Q=1 has no information with unknown offset.

## Exact modulo-four unit cost, every h,D

At m=4 (Q=2), the sharp minimum is hD except:

- h=2 and D odd: 2D+1.
- D=1 and h=3,4: h+1.

Consequently at D=1 the first half-turn size admitting exactly one probe per antipodal pair is h=5 (C10), not h=3 or h=4.

Proof: targets separated by two have a distance-difference fiber whose complement is just ONE antipodal pair of sites; rotating forces z_i=w_i+w_(i+h)>=D for each i mod h. Sum gives W>=hD.

For any even separation d>0, the two vertices of each antipodal pair give identical difference values modulo four, since their exact differences are opposite and even. Both possible residues occur (ramp contains consecutive j), so z_i>=D guarantees D weight outside each possible fiber. For any odd separation d, antipodal vertices give OPPOSITE allowed residues. If D is even, give every vertex D/2 reads: each residue class gets hD/2>=D. If D>=3 is odd and h>=3, give every vertex (D-1)/2 reads and one extra to each antipodal pair arbitrarily. Each class gets at least h(D-1)/2>=D. These attain hD.

For h=2, adjacent targets force every semicircle (two consecutive vertices) to have mass>=D. At total 2D all equal D, so w_i=w_(i+2); antipodal pair weights z_i must each equal D, impossible at odd D. Give all four sites floor(D/2) and three sites one extra. Every fiber has two sites on this square, so the minimum outside weight is D. This proves the exception.

## Noiseless census and exact weighted solution

At D=1 a bank of h probes must select exactly one vertex from every antipodal pair. Write g(i)=1 if vertex i is selected; g(i+h)=1-g(i). Its transition set T={i mod h:g(i+1)!=g(i)} has odd size, and every odd subset of the h cycle edges comes from exactly two such transversals.

Even target separations are resolved automatically. For odd separation d, the two distance-difference fibers are antipodal transversals. Their transition sets are exactly cyclic intervals of d edges on the h-edge quotient: on each of the two ramps the difference changes by 2, hence switches mod-four residue, and on the plateaus it is constant. Every odd cyclic interval occurs by rotating the target pair, including the whole edge set when h is odd. Thus a transversal resolves all target pairs iff its transition set is NOT a cyclic interval. The number of resolving h-banks is exactly

    2^h - 2[h floor(h/2)+1[h odd]].

This is zero for h=2,3,4; then add one probe to the unused vertex of any antipodal pair, thereby preventing membership in any odd-separation fiber. For h>=5 the transition set {0,1,3} is odd and not an interval; its two transversals attain h. Values at h=5..10: 10,28,84,192,438,924.

Arbitrary positive prices at D=1: no repeats are useful. Every bank must cover each antipodal pair, and any such bank with a doubly covered pair automatically resolves all targets. Cheapest among those = sum of each pair's cheaper price plus the minimum extra price (larger of a pair's two prices). Among pure transversals, choose the minimum price whose transition set has at least two runs of ones on the cyclic h-edge quotient. This is exactly noninterval (all-zero forbidden by odd size, all-one is one interval). It has a constant-state linear-time DP: scan g(0),...,g(h-1), remembering first and latest g, first and latest transition bit, and count of 0-to-1 transitions clipped at 2. Append the antiperiodic last transition g(h-1) xor (1-g(0)), close the transition cycle, and accept only count>=2. Add the selected site price at each step; minimize over initial g. Compare the two candidates. This is an exact weighted algorithm, not just a symmetric construction.

## Larger effective modulus: exact symmetric bank in the tight-pair regime

Assume Q>=2 and h>=2(Q-1). Require w_i=w_(i+h)=u_i. Then minimum W is exactly

    2 ceil(h ceil(D/2)/(Q-1)).

Separation d=Q merges the two plateau fibers, leaving precisely two antipodal intervals of Q-1 sites, hence every cyclic interval of Q-1 quotient sites must have sum u>=ceil(D/2). Conversely those constraints suffice. A non-self-inverse residue fiber contains at most one vertex of every antipodal pair (exact differences negate), so its complement has at least W/2>=D. A self-inverse fiber is a union of antipodal pairs. In the first h sites the ramp has j=0,...,d and then a plateau; if d>=Q the ramp contains a consecutive length-(Q-1) run of nonmatching j. If d<Q, a self-inverse class cannot contain the plateau (that would imply Q|d), and it contains at most one ramp site. Its complement therefore has a consecutive length-(Q-1) run too. Thus the interval constraints prove sufficiency. Averaging intervals and balanced cyclic floor increments prove the stated exact symmetric optimum. For even D this is within one read of the absolute lower bound ceil(hD/(Q-1)), and is equal when that bound is even. Odd-cycle punctured masks are different from this antipodal quotient.

## Replays and archive

450,628 independent literal pair-distance histogram checks on h=2..30,D=1..7 and on every one-per-pair transversal h=2..10 reproduce the tariff and census. The proofs do not rely on finite verification.

- [Projective/Frobenius signed-edge defect](https://github.com/eliottcassidy2000/math/blob/9f65a78112db21d59ea1dcfe068d855499cf6bdb/05-knowledge/results/cauchy_tournament_dictionary_projective_frobenius_defect_20261211.md): lift sign is genuinely lost under cyclic quotient; here it survives as the antiperiodic transition word.
- [Golay 23/89 torsion pants gluing](https://github.com/eliottcassidy2000/math/blob/5bb534e6cb16c0c35401414a1089bf18765aee76/05-knowledge/results/golay23_89_torsion_pants_minimal_gluing_erdos_20261212.md): aggregating opposite sites retains even-separation certificates but loses odd-separation phase. Keep the named sheet in the DP.
- [Triangle/book capacity bridge](https://github.com/eliottcassidy2000/math/commit/203fbbe921ef5aae0e3ec9688469e90e455a1518): saturating local constraints needs a separate global consistency check. Here exact pair coverage is insufficient at h=3,4 but enough with a noninterval transition support starting at h=5.

The peer circular interval optimizer and odd-cycle punctured-window law concern related but distinct masks. This is an actual degree-two cycle phase threshold, not a result about the degree-three Moore graph, Pollock conjectures, or prime finiteness.
