# Wang nonvanishing: a four-by-four certificate for Paley type II

**Proved sector, not a solution of the full Wang conjecture.** Suppose
q=p^f=1 mod 4 is an odd prime power and q+1=2ℓ^e for an odd prime ℓ.
Then the Paley type-II sign Hadamard of order 2(q+1) has permanent nonzero
if either 3 is a quadratic nonresidue modulo ℓ, or p=3 mod 4.
Use the [orbit-compression lemma](README.md), changing from the construction
prime p (whose residue always vanishes) to ℓ.

The seminar's [effective residue handoff](https://app.slack.com/archives/C0CR5PHT4LR/p1796883659539099)
and [independent lower-period test](https://app.slack.com/archives/C0CR5PHT4LR/p1796883699535589)
suggested replacing a blind congruence by an independently controlled residue.
Here the surviving observable is an explicit four-by-four permanent, not a
tournament period.

## Proof

Identify the two-dimensional F_q space with F_(q²). The norm-one
subgroup acts by determinant-one multiplication. Take its cyclic subgroup
G of order ℓ^e. Each nonidentity element g acts without fixed projective
points: a fixed F_q-line would imply g belongs to F_q, hence g=±1 by
norm one, impossible at odd order except 1. Thus there are exactly two
orbits on the q+1 projective points. In each, take one nonzero vector
representative and transport it by G; freeness makes this a consistent
choice on the entire orbit.

Use C[x,y]=χ(det(v_x,v_y)) in these representatives, with χ the quadratic
character of F_q and χ(0)=0. This is the symmetric Paley conference
matrix up to simultaneous sign changes, and C²=qI. For the standard
representatives this follows from the quadratic-character correlation
sum -1 at distinct finite positions, canceled by the infinity term;
the row at infinity has zero cross sum since the character has sum
zero. Changing representatives is diagonal sign conjugacy. The new
representatives make C exactly invariant under G.

The two-orbit row-sum quotient M is symmetric since the orbits have
equal size. If U is the matrix of their indicator columns, CU=UM,
hence M²=qI over the integers. Write M=[[a,b],[b,d]]. On doubling the
Paley construction use the fixed matrices A=[[1,1],[1,-1]] and
K=[[1,-1],[-1,-1]], so H=C⊗A+I⊗K. It has four G-orbits, and its
compressed matrix is W=M⊗A+I⊗K. The orbit theorem gives
per(H)=per(W) mod ℓ, up to the overall sign convention for H.

Work now modulo ℓ, where q=-1. If b=0, the two blocks give
per(W)=16ad, nonzero since a²=d²=-1. Otherwise b(a+d)=0 implies
d=-a. Expanding this four-by-four permanent gives
8a²b²-16a²+8b². Using a²+b²=-1, this is

    per(W) = 8[3-(b²-1)²] mod ℓ.

This cannot vanish if 3 is a nonsquare modulo ℓ. For the second
sector, when p=3 mod 4, the integer equation a²+b²=p^f forces
one coordinate zero: reduce mod p, divide both by p, and repeat
until the remaining sum of two squares equals 1. The diagonal entry
a is even (an odd-sized orbit with one diagonal zero term) and the
off-diagonal entry b is odd, so a=0 and b²=q. Hence the displayed
formula is -8 mod ℓ, again nonzero.

## Controls and boundary

Run `python3 check_torus.py` alongside the first replay. For prime
q=5,13,37,61,73,157 it constructs the two projective orbits and checks
the conference quotient and exact small permanent. The residues are
respectively 0,2,5,4,30,6 in the displayed representative conventions.
The q=5 case shows that even the alternate prime can be blind. For
q=73 the criterion on 3 does not apply, but the computed residue is
nonzero. In the remaining two-orbit cases, the exact obstruction is
b≠0 and (b²-1)²=3 modulo ℓ; its relation to the representation
a²+b²=q is a specific next step. Nothing here covers arbitrary
Hadamards or all Paley type-II orders.
