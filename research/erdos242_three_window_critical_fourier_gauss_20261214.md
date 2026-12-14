# Three windows recover the critical row bank up to a logloglog loss

**Theorem.** Put `β=4/9−√3/(3π)`, `L=log log x`. For any fixed `s>2β`, in any fixed compatible reduced prime progression, the full Erdős–Straus row law
```
F(P,r) = τ((P(P+r)/4)^2)/(2φ(r)) · (1+O((log L)^(-(s-2β))))
```
holds at once for all `r≡3 mod4, 3≤r≤R=(log x)^β/(log L)^s`, outside a relative `O((log L)^(-(s-2β)))` fraction of progression primes P≤x. This is unconditional and does not get the bare endpoint or pointwise coverage.

This improves the [critical exponent with loglog loss](https://github.com/eliottcassidy2000/math/commit/86d1e1aa0d35dc24892bf76a065a5ba6a5760146). The upper truncation is fixed-level rather than fixed-degree. At the lower end use *two* additional windows, one assigned to classical Bombieri–Vinogradov in the divisor primes and one to elementary orthogonality across the row characters.

## The sieve accepts exactly one copy even at small primes

As before put `X=(P+r)/4`, `f(e^(it))=|1+2cos(t)|/3`, `w=1−f`; the absolute local Fourier factor at q is f when the valuation in PX is exactly one, and otherwise at most one. Discard `P≤Z=x^ε`, with ε a sufficiently small fixed positive number, and inspect only q≤Z coprime to r and to the fixed progression modulus. For each P mark those q with `v_q(X)=1` independently with probability `w(χ(q))`. The probability of no selection majorizes the full coefficient. Use dimension-one upper sieve weights `λ_d∈[-1,1]` supported on squarefree `d≤x^(1/5)` and supported on products of inspected primes. The pointwise upper sieve inequality applies to this random subset before expectations. The [fundamental lemma in this form](https://londmathsoc.onlinelibrary.wiley.com/doi/full/10.1112/jlms.12663), equation (3.12), gives a constant times the local product. Its dimension condition holds uniformly since the local density is `g(q)=w(χ(q))/q≤1/q`.

To see that exact-one marking really has this density in the progression prime average, expand every exact valuation condition as `1_(q|X)−1_(q²|X)`. For each q the model probability is `1/(q−1)−1/(q(q−1))=1/q`. For a squarefree support d, all terms refer to distinct moduli with radical d and prime exponents one or two, bounded by d² times the fixed progression modulus. Different supports cannot reuse a modulus; coefficients are bounded by one. Thus [Bombieri–Vinogradov](https://doi.org/10.1112/S0025579300005313) gives a uniform arbitrarily high log saving in the original prime average. Consequently for **any** of our selected windows, possibly chosen as a function of r,χ,
```
E_P |Fhat_r(χ)| ≪ exp(−Σ_inspected_q w(χ(q))/q) + O_A((log x)^(-A)).
```
Primes not inspected cost nothing in this upper bound. No global square-deletion bound is needed.

## Three windows and two bad sets

Take `Y=R^100`, `y=exp(KL²)` and `H=⌈log L⌉`. Let `b=β/16`. For any sufficiently large x the three windows, with prime endpoints rounded down, are
```
I0 = ( L^10, exp(b L/H) ],
I1 = ( Y, y ],
I2 = ( y, Z ].
```
Ignore r≤R^(1/2) for the two added windows (not for the theorem). Write `a∞=1/9+2√3/(3π)` and `B∞=1−a∞=2β`.

**Late universal window I2.** The [explicit exceptional-character estimate proved in the preceding note](https://github.com/eliottcassidy2000/math/commit/86d1e1aa0d35dc24892bf76a065a5ba6a5760146), using [the prime theorem with its real secondary term](https://londmathsoc.onlinelibrary.wiley.com/doi/full/10.1112/tlm3.12030), is unaffected by changing Z or replacing q−1 by q. For all nontrivial characters this window contributes at least `(L−2log L)/3−O(1)`. For order m>`L^(2/3)` it gives `B∞(L−2log L)−O(1)`; the real coefficient and the circle alias are O(m^-2) and hence cost O(1) in the reciprocal-prime sum.

**Middle window I1 gains one loglog unit for nearly every r.** For progression classes mod r in the divisor-prime variable q, let `E_r(t)=max_a |θ(t;r,a)−t/φ(r)|`, maximum over units. BV for t≥Y gives `Σ_(r≤R) E_r(t)≪_A t(log t)^(-A)` throughout (R≤t^(1/2)/(log t)^C for every fixed C eventually). By partial summation, use `φ(r)E_r(t)` for a common envelope for the error in the weighted sum on I1, uniform over all χ. Summing the envelopes over r costs O_A(R L^-A), including endpoints, because log Y is comparable to L. Thus for all but O_A(R L^-A) residuals, **every** character gets the uniform phase mean plus additive error O(1) on I1. In particular large-order χ on good residuals contribute at least `B∞log L−O(1)`, since `log log y−log log Y=log L+O(1)`. Bad residuals are retained using I2 alone.

**Short window I0 gains the second loglog unit for nearly every character.** This time do not use prime distribution in classes of modulus r. For each r≥R^(1/2) expand f in its circle Fourier series, with coefficients `c_j=O((1+|j|)^−2)`, and truncate at |j|≤H. The resulting error in the weighted sum over q∈I0 is O((log L)/H)=O(1). Omit q dividing r or the fixed progression modulus: their total reciprocal weight on I0 is O(1), by `Σ_(q|r,q>L^10) 1/q ≤ log r/(L^10 log(L^10))`.

The distinct labels `q^j`, with q in I0 and 0<|j|≤H, are distinct even after reduction modulo r amongst the retained primes. Indeed equality of two such signed powers after clearing denominators compares positive integers at most exp(2bL), which is <r, since r≥R^(1/2); equality over the integers forces the same q,j. Orthogonality over **all** characters mod r therefore gives
```
1/φ(r) · Σ_χ | Σ_q Σ_(0<|j|≤H) c_j χ(q)^j/q |²
  = Σ_q Σ_(0<|j|≤H) |c_j|²/q² ≪ L^(-10).
```
All except O(φ(r)L^-10) characters at that r thus have an additive O(1) error relative to the circle average. The elementary prime reciprocal sum on I0 is `log L−2log log L+O(1)`, by Mertens: the upper loglog endpoint is log L−log H+O(1) and the lower is log log L+O(1). Hence the good modes gain `B∞(log L−2log log L)−O(1)). Bad modes are retained using I2 alone. This is a genuine role for the frequencies discarded by a reading of the large divisor primes only.

## Add the three savings

Bounded/small orders m≤L^(2/3) number at most `R exp(o(L))` and contribute exp(−(1/3−β+o(1))L) using I2. Orders above the threshold in small residuals r≤R^(1/2) are only O(R) modes and also negligible from I2. Large modes on middle-window bad residuals or short-window bad characters total O(R²L^-10) and contribute `O(R²L^(-10+4β) exp(−2βL))` by I2. All other modes have total weight sum at least
```
B∞(L−2log log L)−O(1)
```
by adding the three windows. Their total expected Fourier error is therefore `O(R² exp(−2βL)(log L)^(4β))=O((log L)^(-2(s-2β)))`. This dominates the other errors and Markov gives the stated good set. The Fourier bound controls every unit target at once, and the ratio inversion is fixed-point free at −1, yielding the unordered row law. The method does not assert that α=β without the nested-log loss, or that this exponent is optimal.
