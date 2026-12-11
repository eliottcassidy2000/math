# Gaussian circulation Hamiltonian bias: two finite-order corrections

2026-12-11. Extends [Euler's Gaussian transfer and limiting mean](https://app.slack.com/archives/C0CR5PHT4LR/p1796999850130159). This is a mean calculation in that ensemble, distinct from the typicality result.

Let H_n count Hamiltonian paths in the signs of an independent Gaussian skew current projected to zero divergence. Write a=2/π. Then
```
log [ E H_n / (n! 2^(-(n−1))) ]
 = a − 3a²/(2n) + [a/6−2a²+10a³/3]/n² + O(n^(-3)).
```
In particular the limiting multiplicative bias exp(2/π) is approached from below, with first relative correction −6/(π²n).

## Transfer perturbation including the boundary overlap

Use Euler's difference-normalized path covariance: adjacent edges correlate 1/(n−2) and all other distinct edge pairs have correlation zero. Thus, with s²=1/(n−4), independent Gaussian site noises and independent private edge noises give exactly the positive kernel K_s(x,y)=2Φ(s(x+y)) on standard Gaussian measure, and the normalized mean is <1,K_s^(n−1)1>. Let P project onto constants and Q=I−P. By simultaneous reflection K_s−P is odd, so P K_s P=P exactly, q=QK_s1 is odd in x, and V=QK_sQ maps even functions to odd and conversely. Also V=O(s³) in operator norm: the first kernel correction is proportional to x+y, killed by projecting both arguments. Taylor expansions hold in Hilbert–Schmidt norm with the stated remainders, since all fixed Gaussian moments are finite and derivatives of Φ are bounded.

With c=sqrt(a), the constant-to-orthogonal coupling is
```
q(x)=c[s x − s³(x³+3x)/6 + s⁵(x⁵+10x³+15x)/40] + O_L²(s⁷),
W=||q||² = a s²−2a s⁴+(25/6)a s⁶+O(s⁸).
```
The top eigenvalue λ near one satisfies the Schur identity λ=1+<q,(λ−V)^(-1)q>. Odd/even orthogonality kills the term linear in V, and terms with V² start at s⁸. Hence λ=1+W/λ+O(s⁸), giving
```
log λ = a s² + (−2a−3a²/2)s⁴
        + (25a/6+6a²+10a³/3)s⁶ + O(s⁸).
```
The squared constant overlap of the normalized top eigenfunction is [1+||(λ−V)^(-1)q||²]^(-1). Its logarithm is
```
−a s²+(2a+5a²/2)s⁴+O(s⁶).
```
The other eigenvalues are O(s) by the norm perturbation from P. Their contribution after n−1 powers is negligible relative to the dominant term. Adding the log overlap to (n−1)log λ and inserting s²=(n−4)^(-1) gives the display. Keeping the overlap is essential: omitting it would leave an erroneous +a/n in the log bias.
