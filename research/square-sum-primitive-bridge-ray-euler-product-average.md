# Average number of primitive marked Pell routes

[Euler's per-offset orbit count](https://github.com/eliottcassidy2000/math/commit/f76893185a15d963b397fdb605988bcf77aecd28) and the [split/sign classification](https://github.com/eliottcassidy2000/math/commit/9b8dac1d25b3bdc08cacf481f8cf4c4e0cb8d20e) give a particularly simple global Dirichlet series. Let a(h) be the number of positive primitive unit rays at offset h for the square-sum 5-to-18 bridge. In the earlier notation a(23^e m)=2^omega(13m) for an admissible offset and zero otherwise. Let chi_4 be the nonprincipal character modulo 4 and psi=(./23); then chi_92=chi_4 psi. For Re s>1,

    sum_(h≥1) a(h) h^(-s)
      = [zeta(s)L(s,chi_92)+L(s,chi_4)L(s,psi)]
          / [zeta(2s)(1+2^(-s))(1+13^(-s))].

Thus

    sum_(h≤H) a(h) = C H + O(sqrt(H) log(2H)),
    C = (13/21) L(1,chi_92)/zeta(2)
      = 13 log(24+5sqrt(23))/(21 sqrt(23) zeta(2)).

The last equality is the [analytic class number formula](https://math.mit.edu/classes/18.785/2015fa/LectureNotes18.pdf) with the earlier class-number-one calculation and the fundamental positive unit. The average weights rays, not distinct offset support or distinct g after forgetting h.

## Three pieces of arithmetic bookkeeping

Let F(s) sum 2^omega(13m) over m supported on odd split primes, and F_psi(s) use the same weights times psi(m). The unrestricted split product has at each split prime ratio (1+x)/(1-x), x=p^(-s), while each inert prime cancels between the relevant zeta functions and zeta(2s). The baseline prime 13 already has one choice of shore, so its adjustment is 2/(1+13^(-s)), not a new independent factor at every power.

For F, the spurious ramified factors at 2,23 are 1+2^(-s) and 1+23^(-s) in zeta(s)L(s,chi_92)/zeta(2s). For F_psi the two characters chi_4 and psi agree at split primes and oppose at inert primes. The spurious ramified factors in L(s,chi_4)L(s,psi)/zeta(2s) are 1+2^(-s) and 1-23^(-s). The h=m and h=23m sign gates combine as [(1+23^(-s))F+(1-23^(-s))F_psi]/2. This kills the two 23-factors separately; no independence of sign and splitting is presumed.

For the error term, the Dirichlet hyperbola method and bounded nonprincipal character partial sums give summatory coefficients x L(1,chi_92)+O(sqrt(x)) for zeta(s)L(s,chi_92), and O(sqrt(x)) for the product of the two nonprincipal L-series. Convolve with the Möbius function on squares and the alternating geometric factors supported on powers of 2 and 13. The square factor gives at most the logarithm in the error; the two geometric factors are absolutely summable at 1/2. The tail in the main-term constant contributes O(sqrt(H)) by the same square bound and geometric summation. This proves the displayed asymptotic without a prime distribution theorem.

In particular if H→∞ and G/H→∞, summing Euler's logarithmic floor estimate across offsets gives

    #{primitive pairs (h,g): h≤H, g≤G}
       ~ [13/(21 sqrt(23) zeta(2))] H log(G/H).

Indeed partial summation gives sum_(h≤H) a(h) log(G/h) = C H(log(G/H)+1) + O(sqrt(H) log(2H) (1+log(G/H))); the total per-ray floor error is O(H). Comparable G/H needs finer information about the unit phase. The G≫H statement already separates the local marking from a prime distribution problem: the factor at the dormant ramified prime disappears only when the two sign shores are glued with the correct offset shift.
