# 000134 — exact finite-field complementarity law for three named subspaces

Cycle 175/223. Pinned [README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000134-owf-can-help-key-agreement/README.md) poses a broad structural question: can two individually insufficient ingredients become sufficient jointly? Here isolate the ordinary finite-dimensional vector-space version. No oracle/inverter construction, cryptographic attack or security claim; the full source proof is outside this session.

Let V=F_q^N, A,B fixed subspaces, I=A∩B, S=A+B. Set i=dim I, a=dim A−i, b=dim B−i, e=N−i−a−b. For a third subspace C record
```
 z=dim(C∩I), u=dim(C∩A)−z, v=dim(C∩B)−z,
 h=dim(C∩S), s=h−z−u−v, t=dim C−h.
```
The integer s is the extra *joint-only direction count*: it measures C∩(A+B) modulo the sum of C∩A and C∩B. It is never negative. The remaining seven ordinary membership-region dimensions plus this joint-only block completely classify C relative to the fixed pair A,B.

## Exact number of third spaces for each passport

Using Gaussian binomial [n k]_q, and g_s=|GL_s(q)|=∏_{j=0}^{s−1}(q^s−q^j), the number is exactly
```
 [i z]_q [a u]_q [b v]_q [a−u s]_q [b−v s]_q g_s
 × q^((h−z)(i−z))
 × [e t]_q q^(t(i+a+b−h)),
 h=z+u+v+s.
```
The feasible passports are precisely 0≤z≤i, 0≤u≤a, 0≤v≤b, 0≤s≤min(a−u,b−v), 0≤t≤e. All factors for a feasible passport are positive. Divide by [N h+t]_q to obtain the probability for C uniform among subspaces of dimension h+t.

Proof: choose Z=C∩I. In S/I=U⊕W (dims a,b), the image D of C∩S has dimension h−z, meeting U,W in dimensions u,v, respectively. Choose those intersections first, divide by their sum, then the remaining s-space is the graph of an isomorphism between an s-subspace of the first quotient and an s-subspace of the second. This gives the four Gaussian factors and g_s. For every D, lifts to C∩S with intersection Z are graphs of maps D→I/Z after choosing a fixed section, so q^((h−z)(i−z)) choices. Finally choose image dimension t in V/S and a graph into S/(C∩S), giving the last two factors. Each step reconstructs the subspace uniquely and all the counted possibilities exist.

As a normal form, choose bases in I,Z and both quotient components adapted to the graph isomorphism. Shears into I/Z and S/(C∩S) remove the lifts without changing A,B. Remaining chosen basis vectors realize the joint blocks as triples of lines (e_j,f_j,e_j+f_j) inside independent two-dimensional planes; all other basis vectors are ordinary membership atoms. Thus the stabilizer of A,B acts transitively on each passport; s is exactly the multiplicity of the elementary non-distributive three-line example. No quiver classification theorem is required.

## Sharp complementary-only regime and the hidden three-line obstruction

If C has zero intersection with either A or B but is entirely in their sum, then z=u=v=t=0 and h=s=dim C. Exact number:
```
 [a s]_q [b s]_q |GL_s(q)| q^(si).
```
It exists iff s≤min(a,b). This proves the full attainable joint-only rank ceiling. For instance A,B disjoint lines in F₂² and C their diagonal have no pair intersection, yet the joint-only count is 1, not zero. In F₂³ add a third coordinate line outside A+B instead: all three pair intersections and dimensions remain the same, but joint-only count is 0. The sum rank, not pair ranks alone, resolves this particular ambiguity.

At prescribed passport, the number of nonzero joint-only quotient directions is q^s−1, and the number of physical vectors in C∩S outside its individual-intersection sum is q^h−q^(z+u+v). This distinguishes named rank from raw mass. If C is contained in S and s=0 the two individual components jointly suffice. If s>0 there are necessarily s mixed complementary pairs, not merely unequal scalar capacities.

Exact finite replay over F₂: enumerate subspaces via iterative closure under adjoining one vector, representing their elements as bit sets. For N=0,...,5 take every canonical pair decomposition I,U,W,exterior, enumerate every C, tally its five-coordinate passport and compare with the formula. All 1,461 occupied passports across 23,668 A,B,C normalized triples match exactly. This is a finite check in addition to the field-independent proof.

## Archive crosswalk

- [May full vs fixed-HP staircase tilings](https://github.com/eliottcassidy2000/math/commit/15a6ad91ccbc8fce29e18794bc7e8598a545d1df): splitting full arc coordinates into marked path and remaining bits is a direct sum. If a third observation couples the two shores, the graph-of-isomorphism component s is the exact new rank it can see without appearing in either restriction.
- [March Euler/Royle-Praeger independence](https://github.com/eliottcassidy2000/math/commit/86c73508a619c7c0c612032cdff1b9c25847064f): equal effective dimensions and overlapping parity conditions do not identify a combinatorial family. The new passport records the additional mixed intersection explicitly, rather than equating equal dimension with joint sufficiency.
- [July balanced Fourier overlap lattice LEM-008](https://github.com/eliottcassidy2000/math/commit/367a7644bc1ac3011f9877646a19e1575595d098): the primitive triple relation is a direction absent from pair overlaps. Over a finite field the e+f diagonal planes are an exact elementary circuit model for this relational rank, not a claim about the Fourier coefficients.
- [Abstract-structures marginal-versus-joint quadratic rank index](https://github.com/eliottcassidy2000/abstract-structures/commit/aa85add63c032ddd30bb681a479bebe623d47923) demonstrates that matched ranks do not recover actual chart identities. In the present three-subspace model the five named ranks DO determine an orbit under the stabilizer, but that special conclusion ceases to hold when further marked structures are imposed.
- Peer [simultaneous Gilbreath adjacent-span components](https://github.com/eliottcassidy2000/math/commit/591190bcf138243197d80a2b3b478a8665b9ef03) links blocks by exact low-bit hot offsets; our joint-only rank counts why a component can fail its individual certificate and still have a mixed direction. The actual nonlinear prime-gap admissible set is not a vector space, so transporting the subspace formula requires a separate proof.

The 3-line plane is an explicit finite algebraic microcosm of the user's hidden triangle/tetrahedron family. It is not a proof of Pollock or Gilbreath.
