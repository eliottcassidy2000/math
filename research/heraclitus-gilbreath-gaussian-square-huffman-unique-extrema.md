# Exact uniqueness of the wrapped Gaussian-square rounding extrema

The [attainable resonance range](https://github.com/eliottcassidy2000/math/blob/7414730bf73a43aec71bc4db1aa6a1d649ecfad6/research/cauchy-gilbreath-resonant-huffman-attainability-and-detuning.md) and [certified numerical intervals](https://github.com/eliottcassidy2000/math/blob/822038669747f1471374d919d776f51b9b7fa26e/research/erdos-1440-wrapped-gaussian-huffman-certified-extrema.md) leave a qualitative question: how many extrema are there, and can both be characterized without a two-dimensional grid? At zero detuning the minimum and maximum each occur at **exactly one shift modulo one**. Both are given by one-dimensional monotone root solves (one on each branch of the same function).

Let L=ln 2, X=Z²/(2L) for standard normal Z, and Y={X}. Use the [Kraft functional](https://github.com/eliottcassidy2000/math/blob/f2a657a0af68b0a678cca7c116df0e553849d6cf/research/erdos-1440-huffman-phase-limit-general-functional.md) with
```
g(x)=2^x-x on [0,1], periodically extended,
A(v)=E[g({Y+v})],    B(u)=u-2^u,
R(theta)=max_(0<=u<=1) (B(u)+A(theta+u)).
```
Put M(v)=E[2^{ {Y+v} }]. This is continuous and periodic. The wrapped density of Y is
```
f(y) = sqrt(L/pi) sum_(n>=0) 2^(-(y+n))/sqrt(y+n),  0<y<1.
```
It is strictly decreasing on that interval, by termwise monotonicity (or differentiation on compact subintervals).

## A unique inner optimizer for every shift

Write W={Y+theta}. Directly split the wrap:
```
2^(-u) M(theta+u) = E[2^W] - (1/2) E[2^W * 1_(W>=1-u)].
```
This strictly decreases from E[2^W]>1 to E[2^W]/2<1 as u moves from 0 to 1 because the wrapped law has positive density. Since A'(v)=L M(v)-1, the sign of the derivative of the objective in u is the sign of 2^(-u) M(theta+u)-1. The optimizer u(theta) is therefore unique and interior. This part of the proof works for any strictly positive continuous-law density on the circle, not only a Gaussian square.

## Two outer critical shifts, and exact extrema

On 0<v<1 the incoming wrap mass gives M'(v)=L M(v)-f(1-v): the moving cutoff is Y=1-v, where the 2^fraction value drops from 2 to 1. Thus
```
(d/dv)[e^(-Lv) M'(v)] = e^(-Lv) f'(1-v) < 0.
```
The derivative M' can switch sign only once, from positive to negative. It must switch, since M is continuous and periodic and cannot be monotone unless constant. Hence M has one increasing and one decreasing branch around its unique interior maximum, with the seam as its unique minimum. Its average is 1/L by integration over a uniform shift, so M(v)=1/L has exactly two roots modulo one. They give the unique minimum and maximum of A.

The continuous objective with unique inner optimizer gives the envelope derivative R'(theta)=A'(theta+u(theta)). At a critical shift one has A'=0, so the first-order equation for the u-maximum forces B'(u)=0, i.e. u=u_*:=log2(1/L). Conversely if v is either root of M=1/L, taking theta=v-u_* makes u_* the inner optimizer and R'=0. There are therefore exactly two critical shifts, one maximum and one minimum. In particular both extrema are explicitly
```
theta_ext = v_ext - u_* mod 1,
R_ext = B(u_*)+A(v_ext),
M(v_ext)=1/L,
```
with the choice of branch distinguishing them. No decimal calculation is needed for uniqueness, or for assigning the extrema. A root bracket followed by one-variable quadrature suffices to improve either certified interval.

The derivative argument keeps the one seam where the wrapped density is singular, much as a marked circular carry chart keeps a physical cut rather than only its Fourier amplitudes. It is specific to a strictly decreasing density in that chart: the finite-detuning family need not retain this monotonicity. No prime-window frequency or conjecture is asserted.
