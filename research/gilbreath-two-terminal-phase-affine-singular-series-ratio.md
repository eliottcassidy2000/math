# The two admissible terminal phases have a five-log ratio and a neighboring-prime correction

Compare depth 0 mod 8 at middle length L with depth 4 mod 8 four steps later, at middle length L+4. Each has eleven outsiders around its middle pencil. Let S0(L), S4(L+4) be their *affine* singular series with two free variables, not the singular series conditioned on a particular translation. The [second phase](https://github.com/eliottcassidy2000/abstract-structures/blob/de1347ed7df6bc2edaca1b78a035e008ff91e66a/abstract-concepts/gilbreath-exact-cap-eighteen-four-phase-wheel-tariff.md) has nine distinct fixed offsets versus ten in the first. Therefore it contributes one additional inverse Mertens factor on top of the four from the longer middle run.

Write V(L)=prod_(p≤L)(1−1/p), and write C_s for the phase-s constant (2^{m_s}\prod_{p\ {m odd}}(1-\nu_s(p)/p)/(1-1/p)^{m_s}), where m0=10 and m4=9. The ratio is
```
S4(L+4)/S0(L)
 = (C4/C0) V(L)^(-5)
   · prod_(L<p≤L+4) [(1−1/p)^(-7)/(p−L+1)]
   · prod_(p>L+4) [(1−4/(p−L+1))(1−1/p)^(-4)]
   · (1+O(log L/L)).
```
The proof is term-by-term division of the [pencil formula](https://github.com/eliottcassidy2000/math/blob/3e6722918d441ff9058fa10d3a8530904ef8f93c/research/gilbreath-affine-pencil-multiplicative-tail-and-local-prime-bias.md), which applies unchanged to the phase-4 offsets: the repeated head offset and repeated closing offset are adjacent, and no outsider passes through the pencil center for p>190. The small-prime power in phase 4 is -(L+4+11−9); the old power is -(L+11−10). A prime leaving the tail multiplies the ratio by 1/(p−L+1), times its displayed normalization. Thus p=L+2 and p=L+4 contribute factors 1/3 and 1/5, respectively, when prime. A generic local value must not replace these separately.

There is also a clean logarithmic mean, with no hypothesis about prime-pair correlations:
```
mean over X≤L≤2X, L≡3 mod8 of
  log[(S4(L+4)/S0(L)) / ((C4/C0) V(L)^(-5))]
 → −4.
```
Indeed for p>L+4, write s=p−L. Its log summand is (-4/(s+1)+4/p+O((s+1)^{-2}+p^{-2})). For 5≤s≤X the error and the (4/p) terms have mean O(1/log X) by the prime number theorem in the four fixed odd residue classes mod 8. For s>X the combined summand is O(L/(s(L+s))); summing over primes gives O(1/log X), uniformly in L, via dyadic intervals and the prime counting bound. The finitely many crossing-prime terms also have mean O(1/log X). For each fixed s in [5,X], averaging the prime indicator over L samples a single residue class 3+s mod 8. If s is odd there are eventually no primes; if s is even the average is (2/\log X+O((\log X)^{-2})), uniformly in s by the quantitative PNT in fixed progressions applied to the length-X interval [X+s,2X+s]. Consequently the leading average is (-8/\log X) times the sum of 1/(s+1) over even s in [5,X], tending to −4. This is a **geometric mean** correction, not an assertion of a pointwise limiting ratio.

The actual singular series of all these packets remains a local arithmetic density, not a consecutive-prime occurrence count or a proof of the prime wall.
