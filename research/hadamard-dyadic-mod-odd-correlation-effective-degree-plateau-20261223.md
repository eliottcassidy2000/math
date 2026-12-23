# Dyadic symmetric mod-odd correlation has an exact effective-register plateau

Circular pass 45, directory 000207. Source intro treats Boolean polynomial correlation with weight modulo 3. We study only the symmetric dyadic-periodic subfamily, general odd moduli; no general polynomial bound or cryptographic application.

Fix odd m>=3, D=2^h and n independent fair bits. Let W be their weight. For signs g on Z/D consider |E g(W) exp(2πi W/m)|. Let r be the uniquely nearest integer to D/m (uniqueness since m is odd), L=D/gcd(r,D), with L=1 when r=0. Let
```
c = cos(π |r/D-1/m|),
c_2 = max over other frequencies j mod D of |cos(π(j/D+1/m))|.
```
There is a unique dominant Fourier frequency j=-r mod D, and c_2<c (if D=1 omit the remainder). Then the exact optimal leading constant is
```
max_g correlation = A_L c^n + O((D-1)c_2^n),
A_1=1, A_L=2/[L sin(π/L)] for L>=2.
```
The error is uniform over every sign function, and over fixed D,m the expansion is an asymptotic formula with strictly separated bases.

Proof. Write the D-point Fourier expansion of g. The W expectation of exp(2πi θW) is [(1+exp(2πi θ))/2]^n, of magnitude |cos(πθ)|^n. The unique nearest residue to the cancelling frequency determines c; every other term contributes at most c_2^n because |hat g|<=1. The largest achievable coefficient magnitude at the dominant frequency is
```
max_θ D^-1 sum_(w=0)^(D-1) |cos(2π r w/D - θ)|.
```
There are L equally spaced primitive phase points, each repeated D/L times. For even L, a maximizing sign choice takes one semicircle positive and its antipode negative. The sum of L/2 consecutive Lth roots has magnitude 1/sin(π/L), and flipping the other half doubles it. Divide by L; L=1 is trivial. This proves the coefficient formula and the uniform error by triangle/reverse triangle bounds.

**The effective Boolean degree is exactly L/2, not necessarily D/2.** The optimal sign just constructed has period L and flips on changing the top bit of its L-residue (w->w+L/2). For its Boolean exponent g=(-1)^P this is precisely P=topbit XOR H(lowbits). On binary inputs, the bit j of the weight is the elementary symmetric polynomial of degree 2^j modulo two, by Lucas. Every function of the lower log₂ L−1 bits has symmetric polynomial degree at most L/2−1: express its Boolean function as products of those bits, adding their distinct powers-of-two degree bounds. Thus P has degree <=L/2. Conversely every symmetric polynomial of degree<L/2 depends only on weight modulo L/2: each elementary symmetric polynomial of index<L/2 is a Lucas function of those low bits. It has zero coefficient at the primitive L frequency. For n>=D-1 all these residue distinctions occur, and this proves the exact first symmetric degree able to attain the dominant rate/amplitude. When L=1 use degree zero.

Examples: m=3 and D>=2, nearest r is always odd, so L=D; the optimal dominant cosine is attained already at degree D/2. But m=5,D=8 gives r=2,L=4: the entire leading-order signal fits in the smaller four-phase clock, degree 2 instead of 4. Both D=4 and D=8 see the same closest frequency 1/4 and amplitude. For m=7,D=16, r=2,L=8, another exact plateau. These are actual Fourier/Boolean degree collapses; they do not imply that all finer periodic predicates have identical finite-n correlations.

Archive: central Pascal adjacent-bit dichotomy (Lucas support), circular Pascal staircase boundary Smith compression (dyadic boundary carries), deterministic Pascal borrow row digit test (exact residue digits). Gauss's Rule90 finite-seed compiler likewise separates the effective binary register from its ambient dyadic shell. This theorem concerns weight-residue functions only, not arbitrary nonlinear correlation.
