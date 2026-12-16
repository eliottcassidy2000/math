# Neményi global dimension pairs and a coherent pentagon with nontrivial return

The [fixed-net stress theorem](https://github.com/eliottcassidy2000/math/blob/ee6d2cc979d4016d3411d22dfeccd0cf547a57c1/05-knowledge/results/five_stress_connection_atlas_20261112/STRESS.md) separates a single-valued stress from a single-valued displacement. The [marked Mac Lane comparison](https://github.com/eliottcassidy2000/math/blob/ee6d2cc979d4016d3411d22dfeccd0cf547a57c1/05-knowledge/results/nemenyi_mac_lane_conductor_pentagon_20261209/README.md) separates coherent regrouping from trivial return. Here the two distinctions meet in a single real elastic field. In particular, **a five-dimensional global stress space cannot have a three-dimensional global-displacement subspace** in this fixed-net model.

## Complete dimension list for locally isothermal fixed nets

Use the source hypotheses: connected plane domain, no body force, homogeneous isotropic linear elasticity, no prescribed tractions, and locally isothermal direction chart with a common nowhere-zero squared derivative h. A local square root of any such h gives such a chart: on overlap the derivatives differ by a sign and the primitives by a sign and translation, preserving the coordinate foliations. At an isotropic point use the source's continuation convention. Parameterize the stress by real A,C,p0 and complex B, with deviator q=h(A|z|²+Bz+conj(B)conj(z)+C).

For a closed loop define normalized moments R=(2πi)^(-1)∮h dz, S=(2πi)^(-1)∮zh dz, V=(2πi)^(-1)∮z²h dz. They need not come from a meromorphic h for the following upper bounds. For every loop the source's two exact period tests are
```
single-valued stress: Im(A S + conj(B) R)=0;
single-valued displacement:
    A S + conj(B) R=0,
    κ(A V + conj(B) S) − conj(B S + C R)=0.
```
Here κ is the nonzero physical elastic parameter; p0 is always free. The factor i in 2πi accounts for the minus sign in the second equation.

The possible pairs (stress dimension, displacement dimension) are exactly
```
(5,5), (5,4), (5,2), (4,2), (4,1), (3,2), (3,1), (2,1).
```
Proof:
* If every R=0, and some S is nonzero, the displacement equations force A=B=0 and leave C,p0. The stress dimension is 5 if all S are real, 4 otherwise.
* If every R=S=0, the stress dimension is 5 and the displacement dimension is 5 or 4 according as all V vanish or not.
* If some R is nonzero, the complex first displacement equation determines B from A, and the second determines C if a real solution exists; the dimensions for displacement are at most 2 and at least 1. The stress conditions act on three real coordinates A,Re B,Im B and at least one is nontrivial. If they have rank three, displacement forces A=B=0 and then C=0, giving the pair (2,1).

For exact realizations fix κ=3. The no-R cases follow by using one hole with triples (R,S,V) equal to (0,0,0), (0,0,1), (0,1,0), or (0,i,0) for the first four pairs respectively. For (4,1) use (1,0,i). For (3,2) use two holes (1,0,0) and (i,0,0); for (3,1) replace the first by (1,0,i); for (2,1) add a third hole (0,i,0) to the (3,2) data. Every prescribed triple at a hole a is realized by the principal part
```
R/(z−a) + (S−aR)/(z−a)² + (V−2aS+a²R)/(z−a)³.
```
Sum the principal parts and add a constant to avoid an identically zero h. Delete any zeros of h as well as the poles; the extra loops about zeros have zero periods and add no constraints. The examples concern local isothermal charts on these domains, not the stronger requirement that a globally single-valued conformal primitive exist.

## An actual elastic pentagon that cannot be made a trivial return

There is a simple stronger example with a globally named conformal coordinate: Z=z+1/z² on an annulus 2<|z|<3. Then h=1−4/z³+4/z⁶ has (R,S,V)=(0,0,−4). All five stresses are single-valued; precisely four directions have single-valued displacement. Use A=1, B=C=p0=0, so q=h|z|² and its axes are nondegenerate on the annulus. The first complex displacement period is zero, but the translation period after one positive loop, in the source normalization for 2μ times the complex displacement, is −8πiκ. It cannot be removed by an initial rigid translation.

Cut the loop into four consecutive marked arcs. For each arc keep the entering and leaving displacement germ and the chosen single-valued first elastic primitive. Compose these graph spans by keeping the shared state. Every bracketing of the four arcs is canonically the same list of intermediate states, so both routes of Mac Lane's pentagon agree on the full record. Their common composite nevertheless translates the displacement by the displayed nonzero period. Projecting to stress makes the loop return the identity because stress forgets rigid translation. This is the actual continuation of one fixed Neményi field, not the golden two-branch model, a claim that the two paths of a pentagon disagree, or an absolute-shtuka construction.

The exact implication is that adding coherence checks alone cannot replace a period measurement. On a given net, among already global stresses, exactly the dimension difference in the table gives the minimum number of independent real linear period readings needed to certify global displacement (take a basis of the remaining displacement constraints). The annulus example needs exactly one.
