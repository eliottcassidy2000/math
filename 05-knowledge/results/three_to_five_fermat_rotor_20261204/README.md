# One fixed, two split: rational rotation, Fermat bridges, and Pollock repairs

Follow-up to [the four constructible-leg/hypotenuse triangles](https://github.com/eliottcassidy2000/math/commit/19c9dd2c44afd550f8ef3eb5ca6aeed7a992c1cd). There are two natural operations that look like “the next triangle”. They are different. Keeping them separate makes the 3→5 operation exact, and reveals a genuine modulus-7 constraint and a sharp obstruction to a Pollock unit edit.

## 1. Split the two directed legs without moving the singleton

Write B(x)=(a,b,c)=(x²−1,2x,x²+1), where x>0 is even. Its rational unit rotation is
    w=(a+ib)/c=(x+i)/(x−i).
This is the square of the Gaussian direction x+i, normalized to have norm one; its angle is 2 arctan(1/x). Start with the neutral choice and the two mirror directions
    {1,w,w^(-1)}.
Compose two choices. The support becomes
    {w^(-2),w^(-1),1,w,w²}.
The singleton is still the identity; each mirror branch now has a one-step and a double-step choice. These are not five sides of a triangle. They are five rotations of one direction, on the same unit circle. The exact multiplicities of the two-step words are 1,2,3,2,1; the middle three arise from the two cancellations and the two neutral steps. Thus a fixed singleton at the level of states can carry more histories.

The triangle at w² has sides
    (|a²−b²|,2ab,c²).
It is still primitive, but it cannot be a constructible-hypotenuse triangle: c² has a repeated odd prime. There is no hidden cancellation in this argument. The Gaussian integers x+i and x−i are coprime: their common divisor would divide 2i but their norms are odd. So w^k has exact Gaussian reduced fraction (x+i)^k/(x−i)^k for k>0, and rational coordinate denominator c^k, with the analogous statement for negative k by conjugation. This also ensures the five rotations above are genuinely distinct. See [Conrad's Gaussian-integer notes](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/Zinotes.pdf#page=24) for the norm and factorization framework, and [Gauss–Wantzel](https://www.math.ucla.edu/~rse/algebra_book.pdf) for constructible polygon lengths.

More generally take the four bridge rotations w_j, with distinct prime norms 5,17,257,65537, and integer signed exponents e_j. The rational coordinate denominator of their product is precisely the product of F_j^|e_j|. Quotient by reflection and choice of quadrant. Constructibility of that denominator is equivalent to e_j in {-1,0,1} for all j. This directly produces the 40 constructible-hypotenuse triangles from the known primes: (3^4−1)/2, after removing identity and identifying conjugates. It also explains why cross-composing two different packets can work for the hypotenuse when composing a packet with itself cannot. For example the rotations of (3,4,5) and (15,8,17), using either relative orientation, give (13,84,85) and (77,36,85). Neither keeps the odd leg constructible, as the previous global classification predicts.

## 2. Squaring the parameter instead gives the next bridge

With x=2^(2^(j−1)), B(x) is (F_j−2,2sqrt(F_j−1),F_j). At x→x² the new odd leg is x^4−1=(x²−1)(x²+1)=ac and the new even leg is 2x²=xb. This is not the same as w→w²; the next bridge angle is 2 arctan(1/x²), which shrinks, whereas angle doubling is literal composition of directions. The hypotenuse is constant only in the normalized rotation picture. In the arithmetic picture the old hypotenuse survives as a *factor of the next odd leg*, not as a fixed length.

The first failing successor, after the four constructible bridges, is B(65536)=(4294967295,131072,4294967297). Both legs are constructible, but its hypotenuse is F_5=641·6700417. The global theorem prevents any later prime from restarting this chain of constructible odd-leg/hypotenuse bridges.

A different, exact 7-clock lies on the angle-doubling branch:
    a²−b² = (x²−2x−1)(x²+2x−1).
The factors are odd and coprime since a common factor divides 4x and is coprime to x. For x=2^(2^(j−1)), x alternates 2,4 modulo 7. At 2 the plus factor is divisible by 7; at 4 the minus factor is. Thus these extra branches give:
* (3,4,5) → (7,24,25), the precise canonical triangle on odd leg 7;
* (15,8,17) → (161,240,289), where 161=7·23;
* (255,32,257) → (64001,16320,66049), with 64001=223·7·41;
* (65535,512,65537) → (4294574081,67107840,4295098369), with odd leg 65023·66047.

Only the second of these angle doublings, or of any later formal Fermat angle doublings, gives seven times a prime: for x≥16 both coprime factors exceed 7, one divisible by 7. The divisibility extends to arbitrary powers of a given Fermat rotor: in F_49=F_7[i], w² is purely imaginary and has norm one, so w²=±i and w has order 8. The primitive odd leg of w^k is divisible by 7 if and only if k≡2 mod 4, since its real coordinate vanishes exactly when w^(2k)=−1. This is an actual arithmetic clock, not a Hamiltonian path exclusion or a proof about Chan–Pak.

## 3. From three centres to five rows: the exact Pollock rotation

A second, literal 3→5 starts with three labelled slots n,m,s. Leave the singleton s unchanged and split the other two slots:
    (n+h,n−h,m+k,m−k,s).
For a cubic P, the sum of these five evaluations is
    2P(n)+2P(m)+P(s)+P''(n)h²+P''(m)k².
Thus at a shared centre n=m any orthogonal change of the offsets preserves the five-row total for every cubic simultaneously. This is the same one-fixed, two-split pattern as the orbit picture, but it governs an actual moment-preserving edit.

For w=(x+i)/(x−i), the complete lattice of integral input offsets that rotate to integral output offsets consists of multiples of x−i in Z[i], of index x²+1. Indeed (x−i) must divide an integral input by Gaussian coprimality. Writing the multiple as (x−i)(r+it) gives the two offset pairs
    (xr+t,xt−r) → (xr−t,xt+r).
The squared norm is preserved, while the change on the first squared offset is −4xrt and that on the second is +4xrt. Hence with unequal centres the exact drift is
    −4xrt·(P''(n)−P''(m)).
For tetrahedral numbers the drift is −4xrt(n−m); for octahedral numbers it is −16xrt(n−m). In particular, if the same centre slots are held fixed, no Fermat rotor of this type can make a unit tetrahedral edit or unit octahedral edit. Iterating these moves at fixed centres keeps the tetrahedral drift divisible by 8, and the octahedral drift divisible by 32, since x is even. This obstruction does not rule out a recipe that changes centres, hands off the singleton, or modifies the squared-norm budget.

The earlier (1,7) to (−5,5) move is not just analogous: multiplication by (3+4i)/5 sends 1+7i to −5+5i exactly. The opposite direction is given by x=2, r=1,t=3 above; its squared offset transfer has magnitude 24. With both offsets nonzero and the unordered absolute shape required to change, the sharp smallest transfer magnitude for x=2 is 24: rt=0 preserves the absolute shape; |rt|=1 merely swaps offsets; |rt|=2 produces a zero offset; and |rt|=3 realizes the stated example. For every even x≥4, the corresponding minimum is 8x, realized by r=1,t=2, which yields (x+2,2x−1) → (x−2,2x+1). Hence the three larger constructible rotors start at transfers 32,128,2048 rather than making unit edits, even though their rotations are exactly integral on a sublattice.

## 4. What is and is not fixed

* For directed angles the identity (and unit circle) stays fixed; reflection pairs branches. New same-rotor branches fail squarefreeness, even though they remain exact rational and primitive.
* For the Fermat parameter recursion the old hypotenuse becomes a factor, and the external constructibility gate admits four bridges. This is an arithmetical handoff, not angle composition.
* For the Pollock edit the singleton stays fixed and the two centre rows split into reflected pairs. Orthogonality protects the squared norm, but separate centre weights detect exactly which leg paid the change. The sharp quantified obstruction explains why putting more symmetric freedom inside the two pairs cannot substitute for varying a centre or the singleton.

At the combinatorial level, this is the same action type as the old Platonic self-duality picture (one fixed tetrahedron, one cube–octahedron pair and one icosahedron–dodecahedron pair). It does not identify those solids with particular triangle lengths. In the tournament metagraph a comparable centre can be intrinsically marked by converse, but the preceding mirror-pair analysis supplies no identity turning these rotations into arc flips.
