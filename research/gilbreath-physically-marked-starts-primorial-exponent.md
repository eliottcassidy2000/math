# Two physically separated starts: exact wheel count and primorial cost

[Euler's common-start moment calculus](https://github.com/eliottcassidy2000/math/blob/c95268b9ed91a8fe60a099069976aa9d1164d795/research/gilbreath-power-four-atlas-common-start-moment-calculus.md) counts independent starting residues at a shared gap center. Prescribing their separation before normalization is different. In the named four-phase wheel it can raise the primorial exponent all the way to **one**. This is a theorem about admissible offsets, not consecutive-prime realization or the Gilbreath wall.

## Exact local formula

Write (n=4m). For a finite positive amplitude set (A), let (X_g) be the union of the named offset sets of the (n)-point rails with half-gaps (g,g+d,g,g-d), (d\in A). A nonempty finite set (H\ni0) of even raw start differences asks that all (s+h+X_g) avoid zero mod (p). As in the [four-phase chart](https://github.com/eliottcassidy2000/math/blob/6e264a5a403605a1ed18aea0723d7162b973da7b/research/gilbreath-four-phase-common-start-amplitude-circle-exponent.md), use the single convention that forbidden start offsets are (X_g) rather than (-X_g); in the original start coordinate this reflects (s) and (H). Equivalently the forbidden union is (X_g+H) and we count its missing residues. The count for a pair is unchanged on reflecting (H), and the equations below use (E=H/2).

At an odd (p\le n) and (p\nmid g), put (a=(4g)^{-1}\bmod p), (c=(p+1)/2), and (D=\{0\}\cup\{c+da:d\in A\}), (F=aE\bmod p). Dividing by (8g) gives the complement intersection of the translates by (D+F) of one (L)-site circular interval; (L=\max(0,p-m-\|4^{-1}\|_p)\le(p-1)/2). Let (S_D,S_F) be their shortest circular spans, in grid steps. The number of raw starts is exactly
[
       W_H(a) = \max(0,L-S_D-S_F).
]
Indeed, if either family cannot fit in (L) sites there are no starts. Otherwise each has a unique short lift anchored at 0. If the sumset fits in (L) sites, lift it there. The lifted rectangle relations (z_{d+f}-z_d-z_f+z_0\equiv0\pmod p) are exact over the integers: their absolute value is at most (2(L-1)<p). Thus the span of the sumset in the compatible lift is precisely the sum of the two diameters. Conversely the two lifted intervals give a valid lift whenever their spans add to at most (L-1). The number of shifts of the containing integer interval is then (L-S_D-S_F). For a pair (H=\{0,2r\}), this is simply ((W(a)-\|ra\|_p)_+), with (W(a)=(L-S_D)_+). For (p\mid g) the number is instead (p-| (\{0\}\cup2A)+H\bmod p|). CRT multiplies these counts over the actual wheel primes with the same prescribed integer (H).

## Sharp exponent for fixed marked start differences

For fixed (A,H), define (delta) to be the minimum, over (u\in\mathbb R/\mathbb Z), of the shortest circular arc containing
[
       E u\quad\cup\quad \{1/2+(d+e)u:d\in A,e\in E\}.
]
Here (delta\le1/2) by (u=0). If ((\{0\}\cup2A)+H) fills an odd prime, there is no admissible center for sufficiently large (n): unit centers there already fail once (m\ge p), and singular centers fail by hypothesis. Otherwise, for the least admissible integer center greater than all amplitudes,
[
                \log g_{\min}=(\alpha+o(1))n,\qquad
                \alpha=\frac1{3-4\delta}.
]

For the lower bound, the discrete shift family differs from the continuum family by an (O(1/p)) displacement, and the available span is (3/4-n/(4p)+O(1/p)). All odd primes through (alpha n-O_{A,H}(1)) are therefore forced to divide the center, using the prime number theorem. For the matching upper bound let (Q) contain primes up to (alpha n+n/\log^2 n) and the transition primes (|p-n|\le n/\log^2 n). The singular test holds at these primes, and (p=2) is handled by taking an odd start. At remaining (p\le n), a fixed open interval of phase radius (c_{A,H}/\log^2 n) about a minimizer passes, after removing zero if needed. If (delta=1/2), there are no remaining primes (p\le n). At (p>n+n/\log^2 n), choose instead a short nonzero interval on one side of phase 0. At phase 0 the four unperturbed lanes are the (n)-point arithmetic progression (after normalization); it leaves a circular gap containing at least ((p-n)/4) residues, as the four lanes are intervals. Every marked lane moves by (O_{A,H}(|u|p+1)), so a sufficiently small interval of phases of length (\gg_{A,H}\log^{-2}n) works. No primes above (|A|\,|H|n) can be covered. For the remaining reciprocal interval masks apply the [short-interval CRT argument](https://github.com/eliottcassidy2000/math/blob/6c1d7b95eb80ddc9643c0801b48f8bdd93a93906/research/gilbreath-four-phase-sharp-primorial-exponent-one-third.md#2-why-a-subexponential-multiplier-is-enough) to (g=Qv): the number of masks is (O(n/\log n)), their inverse-interval densities are (\gg_{A,H}\log^{-2}n), and their centered complete correlations have the same simple-pole bound. For every fixed positive (epsilon), this gives (v\le\exp(O_{A,H}(epsilon n))). The transition primes cost (o(n)), giving the upper bound. Restricting/spanning by neighboring multiples of four handles every (n).

## One amplitude and two starts: closed form

For (A=\{d\},H=\{0,2r\}), write (b=\gcd(d,r)). Then
[
 \delta=
 \begin{cases}0,&r/b\text{ even},\\ b/(2\max(d,r)),&r/b\text{ odd}.\end{cases}
]
The four marked positions are (0,x,y,x+y), where (x=ru) and (y=1/2+du). In any arc shorter than (1/2) the rectangle relation lifts exactly, hence its span is (\|x\|+\|y\|). Conversely if this sum is below (1/2), use centered lifts to attain it. In minimizing this sum of two triangular waves, a minimizer can be taken at a zero of one summand: other breakpoints are downward slope jumps, and a constant minimum segment can be followed to its end. At (ru=0) the other distance is 0 if (r/b) is even, and (b/(2r)) otherwise. At (1/2+du=0) the other distance is 0 if (r/b) is even, and (b/(2d)) otherwise. If the resulting minimum is (1/2), the position (u=0) still attains that arc span. This proves the formula, checked independently at every pair (1\le d,r\le35) by enumerating the rational breakpoint grid of step (1/(2dr)).

In particular when (r=d), the formal exponent jumps to one: the first position of the second start and the marked lane of the first are exactly ((p-1)/2) clock steps apart, too far to share the interval for any odd (p\le n) with a unit center. The same obstruction holds for any (A,H) with ((A+E)\cap E\neq\varnothing). The unscaled pair (d=r=1) has a genuine obstruction at 3, not a finite center at exponent one. The scaled pair (d=r=3) has no singular obstruction: its singular union is ({0,6,12}), a singleton at 3 and too small at larger odd primes. This gives the actual sharp contrast **(1/3) for the single start and (1) for the two starts** at the same amplitude 3. The single-start (1/3) here follows from the theorem above (so it does not require the earlier coprimality assumption on the amplitude).

Archive connections: [Zeckendorf path independence](https://github.com/eliottcassidy2000/math/blob/73f6a999628539bb2da8e218cd1f59eb7a87d4a7/04-computation/lrc_zeckendorf_bridge_s451.py) motivates retaining compatible, not independent, positions; [Kummer carry Bockstein](https://github.com/eliottcassidy2000/math/blob/73f6a999628539bb2da8e218cd1f59eb7a87d4a7/05-knowledge/results/jacobian_secondary_kummer_bockstein_thm2695.out) motivates testing whether the marked relation really lifts without a wrap; [Golay-restricted tournament cycle seam](https://github.com/eliottcassidy2000/math/blob/73f6a999628539bb2da8e218cd1f59eb7a87d4a7/session212/cycle-spectrum/PORTS-AND-GOLAY.md) gives a separate example where changing the seam changes the counted objects, despite sharing the same local carrier.
