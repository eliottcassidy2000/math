# Two odd return boards recover the forced-factor-free Project 11 pivot at every prime

The [three framed projections of the released source](https://github.com/eliottcassidy2000/absolute-shtuka/blob/51dccf6cee7f90aaf3864dc644ceaecff35127b5/sources/project11-three-framed-projections-force-all-axis-factors.md) force the common factor [XY(X+Y)]^t in every admitted homogeneous pivot h. Write h=[XY(X+Y)]^t g and put d=δ−3t. There is a fixed integral return-board read of size essentially d+1 that both strips this factor and undoes the powered-head map. Two board sizes suffice to cover **every** characteristic. This only reads the chosen pivot; it is not a common solution to the upstream matrix equations.

## Factor removal over the integers

Choose any odd N≥d+2 and put
```
P_N(z)=1+z+⋯+z^(N−1),    C_N=Z[z]/(P_N(z)).
```
Here z^N=1 and the two factors z and 1+z are units. In fact
```
z^(-1)=z^(N−1),           (1+z)^(-1)=−(z+z^3+⋯+z^(N−2)).
```
The second identity multiplies to 1−P_N(z). These are integral identities and require no invertibility assumption on 2 or N. After dehomogenizing X=1, the forced factor becomes [z(1+z)]^t. Divide it out on C_N using the displayed integral unit. The unique residue representative of degree <N−1 is exactly g(1,z) because deg g(1,z)≤d. Fixing the homogeneous degree d then recovers g itself. The ordinary cyclic board Z[z]/(z^N−1) would instead charge a determinant of 2 for 1+z: multiplication by 1+z has determinant ∏_(ζ^N=1)(1+ζ)=2 for odd N. Removing the trivial cyclic mode is what makes the reduced board unimodular.

## The actual powered head still works

The [released M58801 assignment](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M58801.lean#L14-L54) sends the two binary variables to their respective Witt heads raised to Q=p^m at the stage with depth m+1. Evaluate the first head at 1 and the second at z in C_N⊗F_p; the reported element is h(1,z^Q). If p∤N, substitution z↦z^Q is a ring automorphism: it permutes the N monomials in P_N and is inverted by z↦z^a for aQ≡1 mod N. First undo this automorphism, then divide by the forced factor. This recovers the named residual coefficient vector with the same integer return-board formula for all p∤N; no Fourier roots or extension fields are required. Use N and N+2, which are coprime since N is odd. At every prime at least one board can undo the head dilation. This also works over the algebraic closure by extension of scalars.

The board rank is N−1, either d+1 or d+2 for the smallest odd N≥d+2; a linear read of arbitrary degree-≤d residuals needs rank at least d+1. If the released degree δ varies with p, choose d from a uniform upper bound on δ−3t and retain the actual δ as a tag. This replaces the p-dependent exponent addresses and known high-degree axis product with a small common **format**, not a small common vector. In particular it does not make the projected [joint source equations](https://github.com/eliottcassidy2000/absolute-shtuka/blob/267abc82b0e917991192c39cc3275e76890af975/sources/project11-joint-pivot-and-certificate-coefficient-system.md) prime-independent, since that requires retaining the conditions on the original witness factors before reading h.

The idea reuses the [cycle return versus retained coordinate distinction](https://github.com/eliottcassidy2000/math/blob/c7307f5ec9a910ed8c786d6995fc3a70d8eb9814/research/witt-composite-returns-exact-named-ghost-ambiguity.md) and the [one-packet pivot reconstruction](https://github.com/eliottcassidy2000/math/blob/c61f96fb0f3b26938c8ddcf9798bc179d1eba252/research/project11_two_quotient_arms_reconstruct_auxiliary_pivot.md). Here the factor removal is a unit computation in a finite-ring quotient, not a claim that the Project 11 geometry is the MC3 necklace ring.
