# Linear-length mixed full-chart compiler via orthogonal quadratic reset

Cycle 70/223, 000055 (source protocol excluded; manifest title only). Use the [peer linear reset theorem](https://github.com/eliottcassidy2000/math/commit/5f8071d29c2529243ba2ed80d58aef4c8f1cb2d6), its [full one-apex register extension](https://github.com/eliottcassidy2000/math/commit/69bdd8c7bba1672850f3d01e80b2caba99724cad), and [our moving-root full chart theorem](https://github.com/eliottcassidy2000/math/commit/efcba5bbb8bf0480a235c130bcb76609c273beda). The objective is to upgrade the latter's quadratic-in-dyadic-depth cost, not redo the peer's simpler one-apex chart.

## Exact common reset on a moving-root K-chart
K coordinates (c,x,g)=(h−u+g,u−g,g). The operations E_r=P^r K append a binary block 0·1^r to normalized x/(2g), E_0=K. For an arbitrary length-n bit word w, prepend zero and parse into these blocks. Starting from x=0 with arbitrary odd g and c, the exact integrated effect is
x'=2g·w, c'=c−2g q(w),
where q(w)=Σ_(i<j) w_i w_j 2^max(j−i−2,0). This is the same weighted-pair defect as in the [binary reversal proof](https://github.com/eliottcassidy2000/math/commit/1cd67a9876702f9ab5196fab434f189d9b9d809f), by linear scaling and the independent c translation. For a dyadic state with x=0 only modulo 2^a, the same congruence holds.

Fix D=2^a m, m odd, ℓ=ord_m(2) (ℓ=1 for m=1). A word w with n≤3(a−1)+1 can realize any q(w) mod2^(a−1) by the peer transfer orthogonality theorem. (At a=1 no c correction needed.) Append r≥a copies of K, increasing r if necessary so the total word length n+1+r is a multiple of ℓ; take r<a+ℓ. Then its mixed chart map resets x=0 modulo2^a and changes c by −2g q(w) there. Over the odd ring, a word of length L in this alphabet has form
(c,x,g)→(c+βx+γg, 2^L x+αg,g),
and with L divisible by ℓ it is I+N with N³=0. The m-th power is I+mN+binom(m,2)N²≡I mod m because m is odd. Thus repeat the same block m times. If x started zero on the dyadic rail each copy starts zero and the total shift is −2mg q(w), while the odd chart is fixed exactly. Since mg is odd, any prescribed even c-shift is possible. Word cost O(m(a+ℓ)). This is one synchronized positive reset for an arbitrary moving-root K state, not a replacement by isomorphic one-apex input.

Before applying this reset, append K^R for R≥a multiple of ℓ to clear any existing x dyadically while leaving odd state fixed. The c value need not be known in advance; read it and choose q for the desired target. This realizes ANY c with its prescribed parity, x=0 dyadically, and retains the full odd chart.

## Full moving-root compiler with the sharper cost
For scalar with prescribed odd chart: use established O(m³) odd supplying word, then clear/reset as above. h=c+x matches the chosen dyadic odd target and x zero. For full chart, repeat the previous proof's exact noncommuting MPK register map
g'=h, x'=2h+4u, c'=h−u−g,
invertible over m. The final arbitrary x suffix (length ≤a) depends only on target dyadic x,g, and has computable c-shift b from x=0. To prepay its odd effect, compute the inverse suffix action on the desired final odd K-state. Intermediate reset actions are IDENTITIES over m, independent of the chosen q word. Invert MPK to obtain the supplying odd K-state, and use the improved scalar compiler to set h dyadically to target g. Execute MPK, clear x dyadically, reset c to target c−b, and attach the suffix. The same P and M chart end moves as in 045 reach every parity-compatible state. All operations are positive words.

Total witness length is now O(m³ + m(a+ℓ)), rather than O(m³+a²+aℓ). Use the better bound in either regime. For every FIXED odd modulus m, full mixed chart coverage has order Θ(a) in worst-case word length: the upper is just proved, and the lower follows by counting at most Σ_(j≤s)3^j words against D²(D−1)/2 distinct states. In particular the whole grammar on dyadic powers admits a genuinely linear-depth complete chart compiler, not merely a scalar one.

Every P/K/M multiplies u by at most2 (since h≤u,g≥1) and h≤u. Thus for each fixed odd m the maximal least scalar representative modulo 2^a m is at most a polynomial in that modulus, improving its quasipolynomial height upper bound. The still-needed R=N+o(N) criterion for eventual exact scalar coverage remains much stronger.

## Archive joins
- [Finite p-adic return valuation skeleton](https://github.com/eliottcassidy2000/math/commit/5bb84645df6359fcf8173a74fde5d53dfda415eb): preserve the exact unipotent seed before raising powers.
- [Aligned sparse height resets and Pascal suffixes](https://github.com/eliottcassidy2000/math/commit/dd0ba9656f39c6bb398e52155df850e3ef944ad5): repeated reset must land on the named row/depth, as x=0 here.
- [Peer full one-apex arbitrary-prefix steering](https://github.com/eliottcassidy2000/math/commit/69bdd8c7bba1672850f3d01e80b2caba99724cad): its local Fourier success now plugs into the physically distinct moving-root chart.
This is a finite constructive mixed-modulus theorem with a genuine magnitude improvement, not a solution of Chan–Pak or Collatz.