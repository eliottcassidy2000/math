# Every modulus has a five-slot Pollock box of exponent 4/7 + epsilon

December 10, 2026. This improves the [all-modulus two-thirds box](https://github.com/eliottcassidy2000/math/commit/07878da1c026c2733ae98144d74670a30dac41ea) by leaving the paired ansatz. For each $\epsilon>0$, every residue modulo every $m$ is a sum of five positive tetrahedral numbers with indices $O_\epsilon(m^{4/7+\epsilon})$. In fact all five indices may be required to be $5\bmod 6$. For large $m$, with a box of parameter length $H=\lceil m^{4/7+\delta}\rceil$ for any fixed small $\delta>0$, the representation count is $\gg_\delta H^5/m$ uniformly in the target.

Here $T_n=n(n+1)(n+2)/6$. Put $F(x)=T_{6x-1}=36x^3-x$ and use $1\le x\le H$. The dilation makes $F$ a permutation at every 2- and 3-power (factor $F(x)-F(y)$ by $x-y$ and note that the other factor is a unit). This avoids special stationary branches at those primes, without thinning the residues to be covered.

## The complete local factors

Let $e_d(s)=\exp(2\pi i s/d)$, $C_d(a)=\sum_{x\bmod d}e_d(aF(x))$, and $S_d(a)=\sum_{1\le x\le H}e_d(aF(x))$. For primitive $a$,

$$
 |C_d(a)|\le 2^{\omega(d)}\sqrt d .
$$

For $p\ge5$, the bound for $d=p$ is the standard cubic Weil bound. For $p^{2r}$, expanding around $x\bmod p^r$ forces $F'(x)=0\bmod p^r$, with at most two simple critical branches, each costing at most $p^r$. For $p^{2r+1}$, $r\ge1$, first expand around $u\bmod p^{r+1}$ to force $F'(u)=0\bmod p^r$, and then write $u=s+p^r w$ on each critical branch. The internal $w$-sum is a nondegenerate quadratic Gauss sum times a phase, so each branch costs $p^r\sqrt p$. At 2 and 3 the complete primitive sum is zero by permutation, and CRT multiplies the bounds.

The normalized complete density of five terms is

$$
 \sigma_m(t)=\sum_{d\mid m} \sum_{a\bmod d}^{*}
     e_d(-at)(C_d(a)/d)^5 .
$$

It equals $m^{-4}$ times the number of complete solutions modulo $m$, by orthogonality and grouping characters by reduced denominator. It is uniformly bounded below by a positive absolute constant. At $p\ge5$, nonsingular solutions modulo $p$ lift to every power with the same normalized lower count, by Hensel. The cubic Weil estimate bounds the normalized total error by $32p^{-3/2}$, and at most $2^5$ vectors can have every derivative zero. This gives a summably small loss at large primes. At a small prime at least one nonsingular solution exists for every target: the image of the nonsingular arguments has cardinality at least $\lceil(p-2)/3\rceil$, whose fivefold sum is full by Cauchy–Davenport for $p\ge11$. For $p=5,7$ there are no critical arguments, so the same conclusion with $\lceil p/3\rceil$ applies. At 2 and 3 the complete normalized factor is one by permutation. The lower product over primes is therefore positive. Also the absolute tail of the complete divisor series after any fixed $Z$ is bounded by $\sum_{d>Z}32^{\omega(d)}d^{-3/2}=o_{Z\to\infty}(1)$, independently of $m$.

## A short-box collision estimate including powers

For $d\le H^2$ and $H<d$, the number of $x,y\in[1,H]$ with $F(x)=F(y)\bmod d$ is $O_\eta(Hd^\eta)$ for every $\eta>0$. The square-root threshold $H\ge\sqrt d$ lets one average the potentially large multiplicities of critical fibers instead of charging their maximum.

For $p^e\Vert d$, $p\ge5$, a fixed $x$ has at most three nonsingular inverse arguments $y\bmod p^e$. For singular ones, let $s$ be one of the critical points lifted to $\mathbb Z_p$, so $108s^2=1$. In the residue ball of $s$, expand
$$
 F(y)-F(s)=36(y-s)^2(y+2s).
$$
The coordinate $(y-s)\sqrt{1+(y-s)/(3s)}$ is bijective on $p\mathbb Z_p$ (modulo every power) and converts this to a unit times a square. The square-root count modulo $p^e$ is at most $2p^{\min(\lfloor e/2\rfloor,\lfloor v_p(F(x)-F(s))/2\rfloor)}$. Apply the same factorization to $x$. The factors $x-s$ and $x+2s$ cannot both be divisible by $p$. Hence the bound for the whole fiber is at most a fixed constant times
$$
 \sum_{j=0}^{\lfloor e/2\rfloor} p^j
   \mathbf 1_{\{x\text{ belongs to one of at most four marked classes modulo }p^j\}},
$$
where the classes come from $s,-2s$ for the critical points and $j=0$ is unrestricted. This bound also covers the nonsingular arguments. At 2 and 3 use multiplicity one.

Multiply the bounds over primes and expand by CRT. Each resulting modulus $v$ divides $\prod_{p^e\Vert d}p^{\lfloor e/2\rfloor}$, so $v\le\sqrt d\le H$. There are at most $4^{\omega(v)}$ marked classes and at most $2H/v$ values of $x$ in each. The weight $v$ cancels that denominator. Divisor bounds absorb the number of terms and constant-to-$\omega(d)$ factors into $O_\eta(d^\eta)$. Because $H<d$, each allowed residue $y\bmod d$ contributes at most one $y$ in the box. This proves the estimate.

## Incomplete sum and the exponent

Group the box character sum by reduced denominator $d\mid m$. Work before division by $m$. Use fixed $Z$, large enough that the complete-series tail is small compared to the uniform local lower bound.

1. For $d\le Z$, $S_d(a)=H C_d(a)/d+O(d)$, so these terms give $H^5\sigma_m(t)$ up to the omitted complete tail and $O_Z(H^4)$.
2. For $Z<d\le H^{2/3}$, the same period splitting gives $|S_d(a)|\ll 2^{\omega(d)}H/\sqrt d$, since $d\le H/\sqrt d$. The sum of fifth powers in this range is bounded by $O(H^5\sum_{d>Z}32^{\omega(d)}d^{-3/2})$.
3. For $H^{2/3}<d\le H$, [classical Weyl's inequality](https://www.math.purdue.edu/~twooley/publ/1995%20tws.pdf) gives $|S_d(a)|\ll_\eta H^{1+\eta}d^{-1/4}$. The leading cubic coefficient has reduced denominator $d/\gcd(d,36)$, within an absolute factor of $d$. Indeed the Weyl factor is $(q^{-1}+H^{-1}+qH^{-3})^{1/4}$. The sum of fifth powers is $\ll_\eta \tau(m)H^{5+5\eta-1/6}$.
4. For $H<d\le m\le H^2$, Weyl gives $|S_d(a)|\ll_\eta H^{3/4+\eta}$ for primitive $a$. Spend this bound only on three powers. Orthogonality and the collision bound give $\sum_{a\bmod d}|S_d(a)|^2\ll_\eta d^{1+\eta}H$. Thus the total fifth-power error here is $\ll_\eta m^{1+2\eta}H^{13/4+3\eta}$.

Choose $\eta$ small in terms of $\delta$. The last two bounds are $o(H^5)$ for $H=\lceil m^{4/7+\delta}\rceil$, $0<\delta<1/21$, and the first two errors are smaller than a fixed fraction of the main term after fixing $Z$. This proves the lower bound and positivity. A finite range of small moduli is absorbed by using a full set of positive representatives and the already proved complete local positivity.

The corresponding actual sums still have size $O(H^3)$, not $O(m)$, so this is a stronger congruence theorem, **not** a pointwise proof of Pollock. No claim is made that 4/7 is optimal.

## Archive transfers

- [Tournament shadow compression](https://github.com/eliottcassidy2000/math/commit/1422ea652671d9af20b522f38f0b03116497635b) suggested preserving the structured part exactly and compressing only the residual. The denominator split keeps the full local density in the main term before estimating the incomplete tail.
- [Helly scale-entropy accounting](https://github.com/eliottcassidy2000/math/commit/16f9f48a61ec90aaa7179dbbdd9e55da698564aa) suggested charging each CRT layer by its actual active modulus. The critical valuation branches combine at a modulus no larger than $\sqrt d$.
- [The bounded parity-completion probe](https://github.com/eliottcassidy2000/math/commit/f511dc1aa52680e735fd71e8edc47eef1c0e6e78) suggested testing bad local factors separately, rather than extrapolating a clean-prime bound. The $5\bmod6$ index class makes both bad-prime factors exactly permutations.
- The seminar's hybrid entropy encoding also suggested using a split cost, not the uniform bound for every factor. The even-affine rigidity proof suggested leaving the paired variables altogether. Neither result implies this congruence estimate.
