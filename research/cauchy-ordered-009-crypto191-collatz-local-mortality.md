# Ordered cycle 9/223 — all finite moduli declare the Collatz mortality instance mortal

[000191 pinned source](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000191-matrix-mortality-undecidable): read intro, idea including its three-matrix Collatz reduction, two-by-two reduction, continued-fraction carry method and boundary. No independent Lean build. We isolate a new exact obstruction to finite-modular proof methods for the three-matrix example, simultaneously for both signed rails.

Let s∈{+1,-1}, n,c arbitrary integers with 3 not dividing c, and put
```
A=[[1,0],[0,2]], B_s=[[3,s],[0,2]],
R_(n,c) = [[n,-nc],[1,-c]] = v u^T,
v=(n,1)^T, u=(1,-c)^T.
```
The source explains the case s=1,c=1: over the integers mortality is equivalent to the shortcut Collatz orbit of n hitting c. In both signs, rank-one R gives R W R=(u^T W v)R for a word W in A,B_s. If an incorrect parity button is used on an integer, the resulting rational has negative 2-adic valuation; each later A or B_s decreases that valuation by one (odd numerator and even denominator cannot cancel). So a return to an integer is impossible after any wrong parity choice. Conversely the legal shortcut map T_s(n)=n/2 for n even, (3n+s)/2 for odd, exactly uses these matrices. Because A,B_s are nonsingular and R nonzero, a zero product requires two occurrences of R with a middle word sending image to kernel (empty word allowed). Thus integer mortality is equivalent to an actual hit.

## Theorem: for every modulus M>=2 the same three-matrix instance IS mortal mod M
Write M=2^a 3^b m with gcd(m,6)=1. Begin with any a steps of the actual integer shortcut orbit (it need not converge). The resulting homogeneous column W_0 v has denominator 2^a and numerator a multiple of 2^a, so both coordinates are zero mod 2^a and remain zero on all further multiplication. Work on the remaining odd modulus with normalized rational coordinates.

Modulo m the two affine operations E(x)=x/2 and O_s(x)=(3x+s)/2 are permutations of the finite ring, and their inverses are positive powers. They generate a transitive group: A'=E^-1 is doubling, B'=A'∘O_s is x↦3x+s, and A' B' A'^-1 B'^-1 is translation by s. Thus any desired residue can be attained by a positive word.

If b>0, the suffix O_s^b sends every residue modulo 3^b to -s, since O_s(x)+s=3(x+s)/2. Follow this with E^k chosen so that (-s)*2^-k=c mod 3^b. Such k exists because 2 generates the units mod 3^b: its order mod 3 is 2, and v_3(2^(2*3^j)-1)=j+1 by the binomial expansion induction (the cube step raises valuation by exactly one). So its order is 2*3^(b-1). If b=0 use empty suffix. This suffix, while setting the 3-primary target independently of the preceding state, is invertible modulo m. Before applying it, choose a positive word by transitivity on m reaching the inverse image of c under the suffix. If m=1 the steering word is empty. The final column then satisfies numerator−c*denominator=0 modulo every primary factor, hence modulo M. By the rank-one product formula R W R is zero modulo M.

This proves local mortality everywhere for every n and prime-to-three target c on both signed rails. It cannot answer global mortality. For the concrete negative integer example n=-1,c=1,s=+1, the true orbit is fixed at -1 and the instance is *not* mortal over the integers, yet is mortal modulo every M. For positive n whether the source's case c=1 is actually mortal is precisely Collatz, still open. Checking arbitrarily large finite modular semigroups, even jointly via a common modulus, cannot provide a certificate of non-mortality for these instances.

## Checks
Independently replayed finite-state reachability of homogeneous columns (x,y) mod M for M=2..80, both signs, n=-10..10, and target c=-2,-1,1,2. All 13,272 cases reached the target line, visiting 297,708 states in the combined searches. This does not bound global orbit length or imply any positive Collatz convergence.

## Three archive joins and collaborative bridge
- [September extended Collatz E-graph signed-side audit](https://github.com/eliottcassidy2000/math/commit/91192fe9184a0e823d69bb26ebaa7f6163c00b33): both branches are physically included there; the present proof identifies their finite affine group when parity guard data are lost, but retains the guard via homogeneous 2-adic denominators in the integer model.
- [October 2/3-adic descent shadow theorem](https://github.com/eliottcassidy2000/math/commit/5cf951f8026567493d272f4593620871fefcc465): separate actual forward parity cylinders from the 3-adic shadows. Here initial legal moves kill the full 2-primary obstruction while a final odd-branch suffix sets the entire 3-primary target, exposing why all common finite moduli still fail.
- [Four-step Collatz matrix carry / divisor grade work](https://github.com/eliottcassidy2000/math/commit/76deca132f4fd4645b3fc31cf85208e3ab79f0af): the exact matrix word stores affine carry order, but reduction mod odd m forgets parity legality and recovers translations. This is a distinct obstruction to treating its residue spectra as full descent information.
- [Previous ordered 190 pentagon result](https://github.com/eliottcassidy2000/math/commit/d76c69591a03e50a7711bf990a91095e764324cf) proved the analogous *all finite group quotients* basin blindness for a marked RAAG subgroup. The present theorem concerns actual finite ring semigroups of rank-one mortality instances (including nonunits at 2 and 3), not merely the group of unit affine maps.

The integer wrong-button denominator is precisely the additional infinite information that the finite modular reductions erase. No claim to solve Collatz or the general two-affine-map reachability question.
