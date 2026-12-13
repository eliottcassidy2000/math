# Uncalibrated scalene inversion: exact geometry criterion and sharp rational cost

The [calibrated scalene inverse](https://github.com/eliottcassidy2000/math/commit/d1c627fa024f4d7af08f34b58e34ac3d08ff778a) knows the kept area $S$, and a rational placement adapted to $S$ separates ordered block widths. Here the input is the exact reliability curve and the inner dimension $j$, with **neither the kept area nor the outer dimensions supplied**. The analysis is within the marked block-masked matrix reliability model, not a statement about general bilinear algorithms or an arithmetic descent theorem.

Normalize the half-perimeter to one. If the row/column/inner wire lengths are $a,b,c$, put $\alpha=1-a,\ \beta=1-b$ so $c=\alpha+\beta$ and require $\alpha,\beta>0$, $\alpha+\beta<1$. A block $(u,v)$ of multiplicity $f$ has mass $fuv/S$ and spectral coordinate
$$
X=(\alpha+\beta)\log_2 j+\log_2 S-\alpha\log_2u-\beta\log_2v.
$$
By the prior conjugate formula, the exact curve determines the finite weighted atomic law of $X$ without knowing $S$ beforehand: compute the conjugate, divide by its tilt prefactor and use uniqueness of a finite Laplace transform. Nothing in extraction of the law requires subtracting an unknown common shift.

## A universal geometry, and the obstruction to rationality

**Theorem.** For algebraic $\alpha,\beta$ in the allowed triangle region, one geometry determines every finite integer block multiset from its uncalibrated exact curve at fixed $j$ if and only if $1,\alpha,\beta$ are linearly independent over $\mathbf Q$. It can be arbitrarily close to the equilateral placement.

Indeed, a common spectral atom for two candidate masks means
$$
\log(S'/S)=\alpha\log(u'/u)+\beta\log(v'/v).
$$
Expand these three logarithms of positive rationals in a rational basis for their span. By [Baker's theorem](https://www.mathunion.org/fileadmin/ICM/Proceedings/ICM1970.1/ICM1970.1.ocr.pdf#page=58), rationally independent logarithms of positive algebraic numbers are linearly independent over the algebraic numbers (the real logarithms also give independence from $2\pi i$). Each basis coefficient, a rational linear combination of $1,\alpha,\beta$, must therefore vanish. Their independence forces all three logarithms to vanish. Hence any exact atom identifies $S,u,v$ uniquely. Every mass then recovers the integer multiplicity $f$. For example use $\alpha=1/3+\varepsilon\sqrt2,\ \beta=1/3+\varepsilon\sqrt3$ with positive rational $\varepsilon$ as small as desired. The ordered multiset is recovered, not its address placement.

Conversely a nonzero integer relation $z-\alpha x-\beta y=0$ produces a collision using just one distinct block shape per mask. Start with positive integers $u,v,f$ and replace them by $2^x u,2^y v,2^{z-x-y} f$. Start with sufficiently divisible integers so negative powers cause no integrality problem. The area scales by $2^z$, each atomic mass is 1, and the atom coordinate is unchanged. The shapes differ because $(x,y)\ne(0,0)$. In particular **no fixed rational geometry** suffices at unbounded size without calibration. This necessity argument does not require algebraicity.

If even $j$ is unmarked, the same irrational geometry recovers $S$, $u/j$, and $v/j$ from each atom (use the same logarithm argument on these rational ratios). The only remaining collision is a common scaling of all $u,v,j$ by a positive rational $q$ and division of all multiplicities by $q^2$, whenever the new entries are integral. Conversely that rule preserves every mass and atom. Thus divide $u,v,j$ by their joint gcd and multiply multiplicities by its square to obtain a canonical representative. This is not the symmetric equilateral cube/fourth-power scaling rule: that geometry forgets a different amount.

## Bounded size: an exact rational decoder without knowing the area

Suppose only an upper bound $S\le B$ is supplied, with $B\ge2$, and $j$ is known. Put $M=\lfloor\log_2 B\rfloor$, take any integer $T>\max(M,6)$ coprime to 3, and choose
$$
\alpha=\tfrac13+\tfrac1T,\qquad \beta=\tfrac13+\tfrac1{T^2}.
$$
These are arbitrarily close to equilateral as $T$ increases and give a nondegenerate scalene triangle. Let $L=3T^2$, $A=T^2+3T$, $C=T^2+3$. For any recovered atom form the positive rational
$$
W=2^{L(X-(\alpha+\beta)\log_2j)}=S^L/(u^A v^C).
$$
For each prime $\ell$, let $e=v_\ell(W)$ and write $x=v_\ell(u), y=v_\ell(v), z=v_\ell(S)$. All $x,y,z$ lie in $[0,T-1]$; their relation is $e=Lz-Ax-Cy$. Modulo $T$ it gives $y=-e/3$. Add $Cy$, divide by $T$, then reduce modulo $T$ again to obtain $x=-(e+Cy)/(3T)$. Both reductions use the inverse of 3 in $\mathbf Z/T$. Finally $z=(e+Ax+Cy)/L$. If a prime is absent from $W$, the same inverse applied to $e=0$ gives all three exponents zero, so factoring numerator and denominator of $W$ suffices. This decodes one shape **and the previously unknown area** from just one atom. The other atoms and masses give all shapes and multiplicities. The usual $2K-1$ exact conjugate samples for $K$ distinct atoms are sufficient; this is not a claim about noisy curve samples.

The common denominator order $\Theta((\log B)^2)$ is optimal for a single bounded-size rational geometry. If its least common denominator is $L_0$, use only masks of a single distinct block shape, setting $u=2^x$, $v=2^y$, $S=2^z$ and multiplicity $2^{z-x-y}$ for $x,y\ge0$, $x+y\le z\le M$. These give $\binom{M+3}{3}$ different masks. Subtract the known inner-width constant from the single atom and multiply by $L_0$. It is an integer in $[0,L_0M]$ because $0<\alpha,\beta<1$. A curve with a single spectral atom of mass one contains no further data. Thus injectivity requires $L_0M+1\ge\binom{M+3}{3}$, and in particular $L_0=\Omega(M^2)$. The construction takes $T=M+O(1)$ for large $B$, attaining the order.

I independently checked the prime-exponent decoder for all 22,354 triples $(S,u,v)$ in the tests $B=4,19,100$ with $uv\le S$. Exact injectivity does not contradict [Lagrange's high-contact instability](https://github.com/eliottcassidy2000/math/commit/9a3ac7f14087cc2066e037f4983a989d9899b2e4) near the equilateral placement; this deliberately makes no uniform numerical conditioning claim.

The same near-equilateral decoder works with unknown $j$ if $B$ also bounds $j$. Choose $T>\max(2M,6)$, coprime to 3. Instead set $W=2^{LX}=S^L/( (u/j)^A(v/j)^C)$, and interpret $x,y$ as the prime exponents in $u/j,v/j$. They lie in $[-M,M]$, so each residue modulo $T$ still identifies its unique signed exponent. The two reductions recover the same canonical data and the unavoidable scale ambiguity described above. The denominator lower bound already applies with known fixed $j$, so the quadratic order is sharp here as well. [Neményi's concurrent balanced radix](https://github.com/eliottcassidy2000/math/commit/6a261fcb5adab5d9075e0890ce0dd200d6f64716) gives the same shape and scale information using a different placement; the added points here are the near-equilateral version, the exact rational denominator lower bound, and a single algebraic placement needing no size bound. [Shannon's stronger rational obstruction](https://github.com/eliottcassidy2000/math/commit/07a43af5188a80326efd9037cf1126b0a9ab036e) even holds for finite rational geometry banks and matched row and column histograms.
