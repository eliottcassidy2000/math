# Odd prime-power shore rigidity and sharp dyadic third-to-fourth repair
Session 037. [Pinned heading](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000037-dual-distance-not-sufficient/README.md) only, independent group/Fourier combinatorics.

Let A be a cyclic subset; P=A*A, N=(-A)*A as in session036. For each r>=2, expansion of r-th powers gives a self-defect
Δ_r=sum N(t)^r−sum P(t)^r=(1/2)sum_u (T_r(u)−T_r(−u))²,
where T_r(u_1,...,u_{r−1}) counts translates of the r marked positions (0,u_1,...,u_{r−1}) inside A. Thus Δ_r=0 iff the r-point correlation equals its reflection.

**Theorem 1.** For every odd prime power q=p^a, Δ3=0 iff A is centrally symmetric. This extends the prime-cycle theorem without assuming all Fourier coefficients nonzero.

Proof. Fourier support is invariant under the Galois action on each character order. If no primitive order-q coefficient is nonzero then support frequencies are all multiples of p; the indicator is periodic by q/p and descends to q/p. Apply induction (symmetry of the quotient lifts). Otherwise all units k modulo q are supported. Write u(k)=a_hat(k)/conjugate(a_hat(k)) wherever nonzero. Even three-point correlation means u(k+l)=u(k)u(l) whenever the three frequencies supported, and u(−k)=u(k)^(-1).

For h∈pZ and any units k,l with k+l unit,
u(k+h)u(l)=u(k+l+h)=u(k)u(l+h).
Hence ratio R_k(h)=u(k+h)/u(k) is constant inside each nonzero residue class mod p (use two units of same residue since p odd). Classes nonopposite connect by this identity. Opposite classes share their ratio too by inversion: R_(−k)(h)=u(k)/u(k−h)=R_k(h). Thus the ratio is independent of all units k. Telescoping proves R is a character of pZ. Extend it to a full cyclic character chi; divide u by chi to obtain a function constant on each nonzero residue class. Its partial multiplication law on nonzero residues and inversion when the sum is zero make it a character of F_p (set value1 at0). Multiplying back gives a single character on all supported units. Any supported nonunit h is sum of two units k,h−k, so the same character value holds there. Since q odd, the character has a square root among cyclic characters, and translation by the corresponding half-character makes all Fourier coefficients real. Hence shifted A even. Converse immediate.

**Theorem 2.** Let q=2^a with a>=2 and n=q/2. Every half-turn selector A (exactly one element from each pair {x,x+n}) has Δ3=0. But Δ4=0 iff A centrally symmetric. The number of symmetric selectors is exactly n*2^(n/2) out of 2^n.

Proof. Half-turn relation a(x)+a(x+n)=1 means Fourier support has only odd frequencies and zero; all odd coefficients nonzero because a vanishing primitive coefficient would force divisibility of the 0/1 polynomial by X^n+1, giving equal opposite coefficients, impossible. Any supported triple with sum0 has zero and an opposite pair, or all zero, so its product is real. Hence Δ3=0. For fourth moment equality, all odd k,l,m,w with k+l=m+w satisfy u(k)u(l)=u(m)u(w) by reality of the four-point Fourier product. Set l=1,m=k+h,w=1−h, h even; equivalently u(k+h)/u(k)=u(1)/u(1−h), independent of k. Thus even shifts give a character of the subgroup 2Z. Extend it to a character chi on the cyclic group; u/chi is constant c on odd frequencies, inversion implies c=±1. The sign −1 is itself the character of translation by n, so u is a cyclic character on the support. For symmetry we need a HALF of that character on odd frequencies: for a real indicator with half-turn relation, u(k)=a_hat(k)/conjugate(a_hat(k)); at primitive k odd, does this character necessarily have even exponent? Yes, its exponent cannot be odd because an odd-axis character is compatible with reflection about an odd c as well: central symmetry means reflection x↦c−x, which need not have an integral fixed center. Any character exponent c directly yields a(t)=a(c−t) by Fourier inversion. There is no need to translate by c/2 in an even cyclic group. This is the correct dyadic notion of central symmetry. Conversely reflection makes all correlations even.

For counting, an even c would swap an opposite pair since 2x=c−n is solvable, impossible. An odd c acts without fixed pair on the n opposite pairs (2x=c mod n insoluble) and partitions them into n/2 pairs of pairs, so 2^(n/2) compatible selectors. Distinct reflection axes cannot share a selector: their composition is a nonzero translation, whose subgroup in a 2-power cycle contains n, violating the half-turn relation. There are n odd axes, proving the count.

Exact checks:
[{"q":4,"total":4,"sym":4,"z3":4,"z4":4,"min":null,"ex":null,"hist":{}},{"q":8,"total":16,"sym":16,"z3":16,"z4":16,"min":null,"ex":null,"hist":{}},{"q":16,"total":256,"sym":128,"z3":256,"z4":128,"min":288,"ex":[0,1,10,3,4,5,6,7],"hist":{"0":128,"288":128}},{"q":32,"total":65536,"sym":4096,"z3":65536,"z4":4096,"min":1056,"ex":[0,1,18,3,4,5,6,7,8,9,10,11,12,13,14,15],"hist":{}}]
At q=4,8 every selector symmetric; q=16 first failure, exactly 128 of256 selectors hide asymmetry at third order and all are exposed by fourth. At q32 only4096 of65536 selectors symmetric. The fourth moment minimum among nonsymmetric selectors is 288 at q16 and1056 at q32 (finite exact, no general minimum claimed). This is a literal dyadic 16 threshold, not an implication about Fermat prime17. It connects half-turn/wedge geometry with odd-prime-vs-dyadic local Fourier gluing and the tournament fourth/sixth moment work.

Roots:
- https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto-036-triple-correlation-chirality-shore-moment.md
- https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto-024-sixth-moment-shape-dyadic-resonance.md
- https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-six-wheel-holes-s6-incidence-and-unpaid-replay.md
- Peer skew third-moment cube register: https://github.com/eliottcassidy2000/math/commit/f98636972fd3d6c34ec07845e98dc33ef51caf6e
