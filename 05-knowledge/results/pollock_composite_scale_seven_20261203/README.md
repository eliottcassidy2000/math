# A prime-free seven-octahedron compression, with four decomposition lenses

**Status.** No integer is known to require eight positive octahedral
numbers. The repo has eight-term displays with a protected row
that cannot be retained in seven terms, not certified eight-only
heights. This note gives an explicit infinite polynomial family of
repairs for each fixed residual. It is not an all-integer proof.

## What the four lenses do

For O(i)=(2i^3+i)/3, the twelve known heights requiring seven positive
terms are verified through the cited finite interval in
[the prior Ferrers work](../pollock_ferrers_local_moves_20261203/README.md).
The following table independently verifies their minimum through 309
by the recurrence c(N)=1+min_{O(i)<=N} c(N-O(i)). The last column
lists indices, not values. The prime column is computed for these
small cases; even binary Goldbach is not assumed at arbitrary heights
([Helfgott's ternary theorem](https://arxiv.org/abs/1501.05438)).

| Residual | Zeckendorf values | Prime sum | Triangular values | Seven octahedral indices |
|---:|---|---|---|---|
| 17 | 13+3+1 | 3+3+11 | 15+1+1 | 1, 1, 1, 1, 1, 2, 2 |
| 35 | 34+1 | 3+3+29 | 28+6+1 | 1, 1, 1, 1, 2, 2, 3 |
| 55 | 55 | 3+5+47 | 55 | 1, 1, 1, 1, 1, 2, 4 |
| 61 | 55+5+1 | 3+5+53 | 55+6 | 1, 1, 1, 1, 3, 3, 3 |
| 73 | 55+13+5 | 3+3+67 | 45+28 | 1, 1, 1, 1, 2, 3, 4 |
| 79 | 55+21+3 | 3+3+73 | 78+1 | 1, 1, 1, 3, 3, 3, 3 |
| 80 | 55+21+3+1 | 7+73 | 78+1+1 | 2, 2, 2, 2, 2, 2, 4 |
| 200 | 144+55+1 | 3+197 | 190+10 | 1, 1, 1, 1, 2, 4, 6 |
| 206 | 144+55+5+2 | 7+199 | 190+15+1 | 1, 1, 1, 3, 3, 3, 6 |
| 213 | 144+55+13+1 | 3+11+199 | 210+3 | 1, 1, 1, 1, 3, 4, 6 |
| 225 | 144+55+21+5 | 3+11+211 | 210+15 | 1, 1, 2, 4, 4, 4, 5 |
| 309 | 233+55+21 | 3+13+293 | 231+78 | 1, 1, 3, 3, 3, 3, 7 |

For instance 79=55+21+3=3+3+73=78+1=4*19+3*1. Only
the last display certifies octahedral terms. Independently expanding
the Zeckendorf or prime pieces would cost thirteen octahedral terms
for these particular displays (7+3+3), not seven. The arithmetic roles
are different:

- Zeckendorf is useful as an address or as a way to choose a parameter;
  its digits carry neither an octahedral budget nor a norm.
- Prime addends are not the required scale. The scale must divide an
  adjusted residual; it can be composite. This removes the prime
  search from the family below.
- The polygonal lens is the engine: on half-integer centers a triangular
  summand is translated into a mirrored pair of octahedral indices.
- The polyhedral lens also gives O(i)=4Theta(i)+i, with Theta(i)
  =(i^3-i)/6. A proposed tetrahedral projection must preserve a
  second readout, the sum of the indices. In the seven-term display
  of 79, the projection is 4+4+4+4=16 and the index sum is 15:
  4*16+15=79. A tetrahedral sum alone cannot specify the octahedral height.

## The exact three-axis test

For a fixed residual e let N=O(a)+e. Decreasing the old anchor
just once leaves H=N-O(a-1)=2a(a-1)+1+e. Use an odd scale p
coprime to 3, not necessarily prime. Choose j of three index
pairs to have sum p and the other 3-j sum 2p. Put m=(p-1)/2.
Writing D_p=(p^3+5p)/6, the identities are

    O(m-u)+O(m+1+u) = D_p+4p*T_u,
    O(p-u)+O(p+u) = 2O(p)+4p*u^2,
    T_u=u(u+1)/2.

Let B_j=j D_p+(3-j)2O(p). The sought quotient is
R=(H-B_j)/(4p), represented as j triangles and 3-j squares.
If p divides H and (6-j)p=1+e modulo 4, it is integral.
If 0<R<p^2/64, all offsets from such a representation fit
strictly in their positive pairs (for p>=7). For j=0 ask
R=1 mod 8 and use Legendre. For j=1 apply Legendre to 8R+1:
one odd square gives the triangular term; the other two even
roots u,v agree mod 4, so use ((u+v)/4)^2+((u-v)/4)^2.
For j=2 apply Legendre to 4R+1: one odd root u and two even
roots v,w give T_((u+v-1)/2)+T_((u-v-1)/2)+(w/2)^2.
Reflect negative triangular indices by k -> -1-k.
For j=3 use Gauss (equivalently Legendre at 8R+3).
These are the prior mixed square/triangle forms, here used
without a prime hypothesis on p. Compare
[the prime-scale repair](../pollock_ferrers_local_moves_20261203/OCTA.md)
and [Brady's general paired method](https://arxiv.org/html/1509.04316v2).

## Manufacture the divisor instead of searching for a prime

Fix e>=0. Put D=2e+1, L=1024, and j=1-e modulo 4 in {0,1,2,3}.
For j=0,1,2,3 use k=2913,2459,1897,1071 respectively. For
odd positive x set t=Lx,
    
    p=t^2+D,      a=(k*x*p+t+1)/2.

Then 2H=(2a-1)^2+D=p(k^2*x^2*p+2k*x*t+1), so p divides H.
It is odd, p=D mod 4, and B_j has the required residue.
Since L is prime to 3, some residue x mod 3 avoids 3|p for
every D. When j=0 also choose x mod 32 as follows. Here
p=D mod 32 is fixed, and the map
x -> 2a-1=x(L+k(D+L^2*x^2)) is an odd-unit multiplication
mod 32, so odd x spans all a mod 16. The values of T_(a-1)
span mod 8; since H=1+e+4T_(a-1), choose H-B_0=4p mod 32,
i.e. R=1 mod 8. CRT joins these prescriptions. Thus at least
one residue of x modulo 96 works. Composite scales can be forced
on a full subprogression without factoring: take any admissible x0,
write p0=L^2*x0^2+D, and use x=x0+96*p0*m for m>=1. Then
p(x) is a proper multiple of p0 and all previous phase tests survive.

The height window has a uniform elementary bound.
Let beta_j=j/6+(3-j)*4/3. Then B_j/p^3 differs from beta_j by
at most 3/p^2, and H/p^3 differs from k^2/(2L^2) by at most
(5D+3)/p+1/(2p^2). With p>=1000(D+1) their combined error is
less than 0.006. For the four given k, the exact rational
differences k^2/(2L^2)-beta_j are between 0.046 and 0.050.
Hence 1/32<(H-B_j)/p^3<1/16, as required. For the twelve
listed e the size requirement holds even at x=1.

For each fixed e this gives an explicit polynomial progression of
admissible anchors a, divisible residuals, and a terminating
three-variable square/triangular search giving the six replacement
indices. For growth comparison a is of order x^3, so one chosen
parameter class yields order X^(1/3) anchors up to X, sparser than
the prior prime-averaging result but requiring no prime search.
If e requires seven terms, retaining O(a) is impossible with only
seven total; this construction changes it by one index, the
smallest possible decrement. No claim for an arbitrary prescribed a:
it may not have a suitable divisor in the allowed scale window.

Example e=79, x=1 gives p=1,048,735 (composite), a=994,725,660
and R=13,480,095,073=T_80122+T_80115+84030^2. The seven indices
are 994725659, 444245, 604490, 444252, 604483, 964705, 1132765,
summing in octahedral values to 656173526174815179943239299.
They replace O(994725660)+4O(3)+3O(1), an eight-term display.

Replay: node check.js. The exact finite checker verifies the table,
the constants, and sampled integer parameters; the proof handles
all sufficiently large parameters on every chosen rail.
