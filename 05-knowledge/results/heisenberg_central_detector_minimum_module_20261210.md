# Smallest coefficient module for the Heisenberg central detector

**PROVED.** Let p be an odd prime, P=U_3(F_p), and
Z=[P,P]=<z> its center. A coefficient module M detects the center
if some class in H²(P,M) restricts nontrivially to H²(Z,M).
The minimum dimension over **all** F_p[P]-modules, not just
permutation modules, is
```text
2  when p=3;
3  when p>=5.
```
A [concurrent cohomological calculation](https://github.com/eliottcassidy2000/math/commit/568f2d13f19b30a62f8c5009816cae5092cb389b) independently gives the same minimum. The proof here uses explicit finite group extensions and a power-commutator lower bound.

In both constructions Z acts trivially on M. Thus they give
finite arithmetic local detectors for the
[scalar-blind twins](fermat_absolute_shtuka_nonabelian_scalar_blind_twins_20261210.md):
at the new bad prime, some component evaluates to the same
nonsplit cyclic lift used there. At the new good prime it vanishes.
The statement is about this central restriction test, not a
Habiro descent lower bound or a minimum for every local test.

## 1. A lower bound against arbitrary two-dimensional modules

Represent a class by an extension of P by the additive module M,
with conjugation action prescribed by the representation.
Let X,Y lift the two elementary Heisenberg generators, and set
Z_lift=[X,Y]=XYX^(-1)Y^(-1), the chosen lift of z.
For dim M<=2 the image of the p-group P is conjugate to
upper unitriangular matrices: GL_2(F_p) has Sylow-p subgroup
of order p consisting of such matrices. The center commutator
therefore acts trivially on M, and for every action operator
T, (T−1)^2=0.

For Y acting as T on M, put c=Y Z_lift Y^(-1) Z_lift^(-1) in M.
All Y^i Z_lift Y^(-i) commute, because each is a translate of
Z_lift by an element of M and Z_lift centralizes M.
Expanding (Z_lift Y)^p Y^(-p) gives
```text
[X,Y^p] = Z_lift^p × (binom(p,2)c + binom(p,3)(T−1)c),
```
where the final factor is written additively in M. Indeed the
correction in the i-th conjugate is
sum_(j=0)^(i−1) T^j c = i c + binom(i,2)(T−1)c.
The same formula applies after interchanging X,Y, with inverse
commutator.

For p>=5 both binomial coefficients vanish modulo p.
If X acts trivially on M then [X,Y^p]=1 since Y^p lies in M;
if Y acts trivially use [Y,X^p]=1. If both act nontrivially
in dimension two, they have the same fixed line. Since Y^p is
fixed by Y, it lies on that line and is fixed by X. Again
[X,Y^p]=1. Thus Z_lift^p=1 in all cases and the extension
splits over Z. In dimension one the action is trivial and the
same argument works also at p=3: the (T−1)c term is zero and
the remaining binomial is divisible by p. This recovers the
scalar result and proves both lower bounds.

## 2. A three-dimensional congruence detector

Reduce U_3(Z/p²) modulo p. The kernel consists of matrices
with upper entries in p Z/p² and is elementary abelian of
dimension three. Conjugation descends to an F_p[P]-module
because the kernel is abelian. The lift of z is I+E_13,
which centralizes the kernel, and its p-th power is
I+pE_13, a nontrivial kernel element. Every lift of z has
that same p-th power since the kernel has exponent p.
The cyclic restriction is therefore nonsplit. This works at
all odd p and is optimal for p>=5.

## 3. The exceptional two-dimensional detector at p=3

Let N=(Z/9)^2 and let X of order three act by the integral
matrix
```text
T = [[0,−1],[1,−1]],       T²+T+I=0.
```
Form N ⋊ <X> and reduce N modulo 3. The quotient is
(F_3)^2 ⋊ C_3; its nontrivial unipotent action has rank-one
T−1 and exponent three, since the norm 1+T+T² vanishes.
It is the order-27 Heisenberg group: the images of X and
Y=(1,0) generate it, and their commutator is the central
nonzero vector (T−1)Y modulo 3.

The kernel 3N has dimension two. The commutator lift
(T−1)Y=(-1,1) is in the abelian N and centralizes 3N,
but has order nine. Its cube 3(-1,1) is nonzero in 3N.
The extension hence detects Z in dimension two. This is
exactly where the binom(p,3) term in the lower bound can
survive, rather than a special choice of permutation action.

For the arithmetic use, when the decomposition image is Z and
Z acts trivially, choose a scalar functional on the module
taking value 1 on the displayed p-th power. Its local restriction
is the usual nonzero cyclic H² generator. In the bad twin
that generator has nonzero local inflation by the archived tame
lifting test. The good twin's new prime admits the lift, so all
such scalar components there vanish. This construction marks
a class and a local component; it does not identify the class
with the original joint descent obstruction on Habiro.
