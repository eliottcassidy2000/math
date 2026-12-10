# Exact odd-modulus orbits for a marked tournament prefix

Euler's [simultaneous residue control](https://app.slack.com/archives/C0CR5PHT4LR/p1796937897411879) starts with the one-apex address. The [four-register transfer](https://github.com/eliottcassidy2000/math/tree/8be0b0e9cf9c4c627fa12d1d66c9499d0ef60788/05-knowledge/results/chan_pak_reusable_prefix_four_register_transfer_20261210) lets us start with a prescribed arbitrary marked tournament. For safe **transitive** prefixes, keeping deletion count b fixed, there is an exact orbit law at every odd modulus. It contains a genuinely coupled obstruction: the 3-adic height at a fixed continuation can depend on the doubling order at other primes.

Use H=h(C), b=h(C−v), K the marked two-passage reader. A safe prefix means that the attachment does not lose any path of the ordinal source (an unflipped innermost sentinel suffices). The elementary moves are the neutral singleton D and the two-vertex marked prefix P:

    D: (K,H) ↦ (2K,H),
    P: (K,H) ↦ (4K−b,H+2K).

Modulo an odd M these are permutations, so inverses are physical positive powers. The answer below holds allowing all safe transitive prefixes, not just the two moves.

## Exact orbit

Set G=gcd(M,b), N=G/gcd(G,K), and L=ord_N(2) (L=1 if N=1). A continuation K* is accessible iff K* mod G belongs to the doubling orbit of K mod G, comprising L classes. Given one path of operations to K* with obtained H_ref, the accessible heights above K* are precisely

    H* ≡ H_ref mod V.

Construct V prime by prime. For p^e exactly dividing M write s=min(e,v_p(K*)), t=min(e,v_p(b)), allowing v_p(0)=∞. The valuation of V is min(s,t), **except** when

    p=3,   s<t<e,   and v_3(L)>t−s−1;

then it is s+1. Since v_p(gcd(K,b,M)) and the doubling orbit mod G are invariant, the same V works for every K* in the orbit. In particular if b is invertible modulo M all pairs are accessible. At any single odd prime power the exception cannot occur: if p=3 and s<t<e, the order of 2 modulo 3^(t−s) has valuation exactly t−s−1.

## Proof

The full safe transitive m-prefix reads K→2^m K−bY and H→H+XK−bQ, where X=Σ_{j switched}2^(m−j) and Y=Σ_{j switched}2^(j−1). Thus a word has affine form

    K→2^a K+cb,     H→H+αK+βb,

and modulo 3 the coefficients always satisfy α=2^a c. For a single prefix this follows from 2^(m−j)≡−2^m 2^(j−1) (mod 3), with c=−Y. It is preserved by composition since 2^(2a)≡1. Each height shift is divisible by gcd(K,b,M), and the horizontal condition is necessary. Conversely Q_0=P D^(−2) translates K by −b, adding K/2 to H; together with D it reaches all horizontally allowed continuations. Take the baseline H_ref by these two operations.

The extra 3-obstruction concerns a word fixing K* exactly. Its exponent a is a multiple of L. At an exceptional prime the lifting-the-exponent identity gives v_3((2^a−1)K*)≥t+1 (also for a=0). The equation cb=(1−2^a)K* mod 3^e therefore forces c divisible by 3 since t<e. Hence α is divisible by 3 as well; the total height shift is divisible by 3^(s+1). This applies even if the two paths to K* used different safe prefixes: invert their formal affine maps modulo M, which preserves the same coefficient congruence, to compare heights by a loop at K*. The inverse expression is used only for the necessary invariant, not to claim a reverse tournament growth move.

For sufficiency it is enough to find vertical loops with the claimed valuation at each prime separately: shifts add at fixed K*, so they generate the subgroup given by the gcd of all loop increments and M. Put A=D Q_0 D^(−1). The commutator of Q_0 and A shifts H by ±3b/4, and A Q_0^(−2) shifts H by −3K*/4−b. These formulas directly give min(s,t) at p≠3 and t at p=3 when t≤s, unless the claimed valuation is already e.

It remains p=3 and s<t.
- If t=e, the translation order n=M/G is a 3-adic unit. Q_0^n fixes K* globally and its height shift at 3 is nK*/2, of valuation s.
- If t<e and v_3(L)=t−s−1, first apply D^L and then Q_0^n, choosing nb=(2^L−1)K* mod M. A solution exists by the definition of L; at 3 any solution n is a unit by the exact valuation t of the numerator. The height increment is n·2^L K*/2−bn(n−1)/4, of valuation s.
- In the exceptional case, either the vertical shift −3K*/4−b, or the same shifted value computed at 2K* by conjugating with D, has valuation exactly s+1. This is immediate if t>s+1; if t=s+1 their leading coefficients cannot both cancel modulo 3. If s+1=e nothing more is required.

This proves equality of the orbit, and all constructive loops use positive realizations of D and P modulo M. They only add vertices outside the fixed marked core.

## Physical coupled case

Take the eleven-vertex core (outgoing adjacency masks, marked label 0)

    [1978,2012,2025,2032,2020,1986,769,1344,1536,1152,64].

Its exact packet is (H,b,K,J)=(1999,195,2386,156). Use M=117=9·13. Then G=39, N=39, L=12 and (s,t)=(0,1) at 3. Thus at (K^*=K) modulo 117 all 39 heights in H mod 3 occur, and **no height in either other class** occurs, by any safe transitive-prefix extension. Yet at modulus 9 alone the height can be changed freely at fixed continuation: there L=ord_3(2)=2. It is the 13 clock, not a local 3-adic defect, that forces the missing class when the readings are coupled.

This is an exact residue theorem for a prescribed physical source. A nontransitive prefix can change b and leaves this fixed-b classification; no absolute witness selector is claimed.
