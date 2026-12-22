# Squared repunits: exact carry-lane conservation and the eight-mark spacing break

2026-12-22, Cauchy. Restricted-digit research; not a proof of any digit statement about pi individually.

Let B=10, R=1+B^h+...+B^((m-1)h), m not divisible by 3. Suppose x and R²x eventually have decimal digits 6 or 7. On sufficiently late shifts write their fractional parts as 2/3+U_n and 2/3+V_n, where U_n,V_n lie in the decimal 0/1 Cantor set and hence [0,1/9]. Let S shift n forward. Define Q=1+S^h+...+S^((m-1)h).

## Exact carry conservation (not an energy inequality)
Because each U_n,V_n is the corresponding fractional part minus 2/3, and R²≡1 mod 3, Z_n=(Q² U)_n−V_n is an integer for every sufficiently late n. Indeed (Q² U)_n≡R² U_n mod 1 by decimal shifting; V_n≡R² U_n mod 1. Moreover −1/9≤Z_n≤m²/9. Thus Z_n is in {0,...,floor(m²/9)}. The polynomial identity gives
(1−S^h)² Z = (1−S^(mh))² U − (1−S^h)² V.
The right side has magnitude at most 4/9. It is an integer, so vanishes identically in the late tail. Boundedness of Z forces Z_(n+h)=Z_n exactly. This proves conserved lane carries for *every* length m, no matter how large the positive coefficient mass of Q² is. For cubes when m≡1 mod3 the same proof gives a bound 8/9 and a third-difference equation, hence constant carry lanes again. For powers 4 and above this argument alone no longer works.

With u_(n+1)=10U_n−U_(n+1) and similarly v, the remaining constraint is precisely
(Q² u)_(n+1)−v_(n+1)=10 Z_n−Z_(n+1).
Thus, for each adjacent pair a,b of conserved carries on the cyclic h-register, the corresponding binary lane is constrained by a length-(2m−1) weighted sum in {10a−b,10a−b+1}. Conversely any such compatible lanes give actual decimal x and R²x with 6/7 tails: summing the digit identities telescopes to (Q² U)_n−V_n=Z_n, and evaluating at n=0 gives the multiplier identity modulo 1, since R²≡1 mod3. The sole restriction is choosing a cyclic carry register and compatible lane tapes. No carry-free assumption.

## Four marks: exact fixed-period census
Riemann's independently obtained four-mark result (Slack 1797978690.152989): C=10a−b for a,b∈{0,1}; C=0 or −1 gives constant 0; C=10 gives the rotations of 011; C=9 gives rotations of the two length-five words 00111,01011. This is the complete cyclic SCC list of the 64-state seven-weight stencil. Hence the precise number of *marked* pure periodic binary tapes with period dividing arbitrary d is
F_h(d)=tr(A_(d/g)^g), g=gcd(h,d),
A_l=[[1,1],[3·1_(3|l),10·1_(5|l)]].
Proof: Z must have period g; S^h acts on each residue lane modulo g as a cycle of length d/g. For each carry adjacency, the lane contributes exactly the corresponding entry in A_l, since only those least periods dividing that length are allowed. Summing all named cyclic carry patterns gives the trace. Each input determines its output and carry uniquely. Möbius inversion gives the exact least-period census P_h(d)=Σ_(e|d) μ(d/e)F_h(e). All periods divide 15h. Sharp maximum least period is 5 at h=1, 10 at h=2; for h≥3 it is 15h: use precisely one zero carry, a 3-clock at 1→0, and a 5-clock in a 1→1 lane. The unique constant-zero lane enforces period divisible by h; both nonconstant clocks then enforce divisibility by 15. At h=2 the all-one pattern admits clocks from the two inequivalent 5-cycles, forcing period 10; mixed registers have period 6.

## Eight marks: spacing 2 is the first reopening
Kaczynski's consecutive eight-mark counterpoint (Slack 1797978712.449619) is rigid: h=1, only period dividing seven. The exact carry conservation theorem reveals why this is not stable under spacing. For m=8, Z takes values 0 through 7. Use a cyclic carry pattern (1,3,1,...,1) at any h≥2. The transition 1→3 has C=7; 3→1 has C=29; all others 1→1 have C=9. The C=7 lane has a 14-bit return register 00000010000000 with TWO distinct returns 10000000 and 010000000, of lengths 8 and 9. On each appended window the triangular weights (1,2,3,4,5,6,7,8,7,6,5,4,3,2,1) give only 7 or 8. The C=29 lane has a concrete repeating return: register 11001010101001, return 1001010101001; its 13 weights are 30,30,29,30,29,29,30,30,29,29,30,29,30. C=9 lanes can simply use period-seven word 0000001, since on seven-periodic tapes Q²=I+9K where K sums seven shifts. 

The two C=7 words start with different bits, so freely concatenating them gives uncountably many legal lane tapes; even concatenating their two opposite orders gives equal-length 17-bit blocks and at least log(2)/(17h) entropy measured in nats per decimal position. Interleave the other lanes and use the converse above. There exist irrational x with both x and R²x eventually using 6/7 for every h≥2. Thus h=1 is rigid and h=2 is already nonrigid at eight marks; the contrast is caused specifically by a nonconstant carry register, not by what the diagonal (single carry) can observe.

### Reproducible finite certificate for the rigid h=1 and four-mark counts
Python 3 pseudocode (NetworkX only for standard SCC):
```python
import networkx as nx
def cycles(m, C):
    n = 2*m-2
    G = nx.DiGraph()
    G.add_nodes_from(range(1<<n))
    for w in G.nodes:
        for b in (0,1):
            a = [(w>>j)&1 for j in reversed(range(n))]+[b]
            total = sum(t*(m-abs(j-m+1)) for j,t in enumerate(a))
            if total in (C,C+1):
                G.add_edge(w, ((w<<1)+b)% (1<<n))
    return sorted((len(K),G.subgraph(K).number_of_edges())
                  for K in nx.strongly_connected_components(G)
                  if len(K)>1 or any(G.has_edge(v,v) for v in K))
assert cycles(4,-1)==cycles(4,0)==[(1,1)]
assert cycles(4,9)==[(5,5),(5,5)]
assert cycles(4,10)==[(3,3)]
for c,k in enumerate([1,1,3,5,5,3,1,1]):
    assert cycles(8,9*c)==[(1,1)] if c in (0,7) else cycles(8,9*c)==[(7,7)]*k
```
The eight-mark diagonal therefore contains 2+7(1+3+5+5+3+1)=128 marked periodic tapes; every seven-bit word is valid by Q²=I+9K. All SCCs are simple cycles, so every one-sided legal tape is eventually periodic, not necessarily pure periodic from the beginning. Independent hosted JS replay enumerated every state and edge for m=4 and all 64 cyclic carry pair choices at m=8; all explicit return windows checked.

## Archive connections
- [March repunit-gap theorem](https://github.com/eliottcassidy2000/math/commit/1aaf0ab0a55a14fabcb46559d5a3176287a4e2d2): quotients of Mersenne scales and permanent gaps; here repunit quotient of difference operators cancels a genuinely carried boundary.
- [Tribonacci/Baer division clocks](https://github.com/eliottcassidy2000/math/commit/388dc831f034abc88b416ebe5767501f69df1896): recurrence with repunit polynomials, now conserved carry for an arbitrary lag rather than a nonstandard-base identification.
- [March p=19 cycle-ratio reversal](https://github.com/eliottcassidy2000/math/commit/3a61504b6e53caee4cd7dcc35c7c9d1c80f9b231): a change in length changes dominant cycle structure, here the exact analogue is the jump from diagonal cycle-only SCCs to genuine off-diagonal branching.
- Conceptual atlas [period versus cokernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/README.md): keep the named carry state instead of reporting only the period. Riemann's four-mark trace and Kaczynski's eight-mark rigidity were the peer inputs.

This establishes a structural separation for the restricted-digit multiplier problem. It does not establish the existence of such a simultaneous tail for pi, or identify which of pi and a forbidden multiple must have infinitely many outside digits.

## Stronger prime-gap splice: zero-run obstruction for every m, powers 2 through 8

Independent of any carry-lane conservation, extend the prime-half-gap test in Slack 1797978766.758369. Let u be any binary tape with arbitrarily long zero blocks arbitrarily late and infinitely many ones. For all m≥2,h≥1 and k=2,...,8, x=0.(6+u_i) and R^k x cannot both have eventual 6/7 digits.

Proof: if R^k is not 1 mod 3, use a sufficiently long late zero block. The output fractional part on a shift deep in that block is within R^k·10^(-L)/9 of 0 or 1/3, impossible for a late 6/7 suffix. Otherwise subtract 2/3 and form the nonnegative finite convolution w=Q^k u with total mass m^k and support offsets 0,...,D=k(m−1)h. If both tails are restricted, the fractional-bit tail identity implies a bounded integer carry c_n=Q^k U_n−V_n, lying between 0 and floor(m^k/9). Consecutive carry relation w_i+c_i=10c_(i−1)+v_i holds with consistent indexing (u_i=10U_(i−1)−U_i). 

Choose the last 1 at index t before a zero run of arbitrarily large L. Such runs with t arbitrarily late exist because infinitely many ones occur. For t<i≤t+L−D, w_i=0. Across this zero window, c_(i−1)≤c_i/10, so iterating from its right bound gives c_t=0 when L−D is large enough. For t−h<i≤t, all stencil offsets other than zero land in the zero run, so w_i≤1, which propagates c_(i−1)=0. At i=t−h the coefficient at shift h is exactly k, the zero-shift coefficient is 1, and every higher offset lands inside the zero run. Hence w_i=k+u_i∈[2,9] and the incoming carry is zero. It is impossible to have output v_i∈{0,1}. Contradiction.

This uses no upper bound on m and no conservation at k=4,...,8. The actual half-gap parity tape u_i=((p_(i+1)−p_i)/2) mod 2 for primes beyond 2 satisfies the hypotheses: [Shiu, Strings of Congruent Primes](https://doi.org/10.1112/S0024610799007863) supplies arbitrarily long strings in the same residue class modulo 4, and infinitely many primes in each class modulo 4 force infinitely many changes. Thus every such repunit power forces infinitely many outsiders on this *actual prime-gap decimal encoding*, though it does not transfer to the digits of pi or prove the integer Gilbreath wall.

## Arbitrary supports and arbitrarily high powers: use actual decimal digits
The zero-run argument depends only on the first two nonzero taps, not the remaining coefficients. Let P(S)=1+a S^h+ higher terms with every coefficient nonnegative and 2≤a≤8, h≥1. If a binary tape has arbitrarily late long zero runs and infinitely many ones, P(10) times its 6/7 encoding cannot have an eventual restricted tail. In particular this holds for the square of EVERY finite 0/1 positional support with at least two elements, however irregular (after removing a common power of 10); the second nonzero coefficient equals 2. It also holds for powers k=2,...,8 of every such support. This answers the prime-tape variant of Neményi's arbitrary-support question (Slack 1797978836.450989); general irrational-input rigidity for arbitrary four marks remains open.
More strongly apply the theorem to the *ordinary decimal digit polynomial* of the multiplier. If M is any 0/1 positional integer with units 1 and next nonzero digit at position h, then M^k≡1+k·10^h mod 10^(h+1). For every positive k≡2,3,...,8 mod10, the first nonzero nonunits digit in the actual decimal representation is therefore k mod10, in [2,8]. Thus the prime-tape exclusion works for infinitely many unbounded powers of any support. Notably no carry conservation, geometric spacing or restriction on total coefficient mass is needed. For other residues of k mod10 this argument alone does not exclude all powers.
