# Exact Fourier coefficients of the nine-ticket boundary oscillation

Use [the explicit two-lobe boundary tube law](https://github.com/eliottcassidy2000/math/blob/7b8794b2cea682acb56e05d287aaab85cd398a9a/research/gilbreath-ferrers-nine-ticket-boundary-cantor-tube.md). Let H=5/72, L=log 8, d=log(3)/L. For a tube of radius t/2 on the full real line, its length divided by t^(1−d) is f({log_8(H/t)}) when 0<t≤H, with
```
f(u) = H^d [6 exp(−dLu) + (12/5) exp((1−d)Lu)],  0≤u≤1.
```
For the Fourier convention c_k=∫_0^1 f(u) exp(−2πiku) du, every coefficient is
```
c_k = 4 H^d L / [(dL+2πik)((1−d)L−2πik)].
```
Integrate the two exponentials: exp(−dL)=1/3 and exp((1−d)L)=8/3, so both numerators simplify to 4H^d. Adding the fractions gives the formula. The coefficients are absolutely summable and none vanish. Thus the oscillator has no missing integer harmonics, yet keeping |k|≤K approximates the whole tube profile uniformly with error at most 2 H^d L/(π² K), by bounding each denominator product below by (2πk)^2 and summing the tail. The averaged normalized tube length under uniform logarithmic phase is exactly 4H^d/[L d(1−d)].

Equivalently, for the infeasible gaps their length-power generating function is 2H^s/(1−3·8^(−s)), initially for real part of s greater than d by the exact length census. Its poles are s_k=d+2πik/L. Direct substitution gives the same Fourier coefficient as twice the residue at s_k, multiplied by H^(−2πik/L)/[s_k(1−s_k)]. This last factor expresses the conversion from discrete lengths to measured tube volume. All statements are for the synthetic Ferrers spend model.
