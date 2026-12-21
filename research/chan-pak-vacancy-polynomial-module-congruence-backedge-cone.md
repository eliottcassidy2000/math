# Vacancy polynomial is the exact compositional register for tournament modules

Extends [Euler's path-cover Newton expansion](https://github.com/eliottcassidy2000/math/blob/6fc30ed980a70c6d6f9c403b1f097c3db14cdf58/research/euler-chan-pak-vacancy-path-cover-newton-basis.md) and [Shannon's one-vacancy Chan–Pak bridge](https://github.com/eliottcassidy2000/math/blob/d01fd037ef29624ac6fcbd5f2bb588f08439f51a/research/shannon-chan-pak-one-vacancy-cyclic-phase-safety-polynomial.md). The entire marked path-cover polynomial, not just HP, is precisely the information needed to substitute tournaments as modules. A single two-vertex graft, iterated, recovers every coefficient from Hamilton-path counts alone.

Let C_j(T) count unordered covers of all vertices by j nonempty directed paths. Write
```
P_T(k)=Σ_j C_j(T)(k)_j,
V_T(k)=P_T(k)/k = F_T(n+k).
```
Here (k)_j is falling factorial, and P_T(k) counts k labeled path slots, some empty. V_T(1)=HP(T). Euler's odd-cycle formula is equivalent to P_T(k) having a positive integer expansion in ordinary powers k^j, with signs determined by disjoint odd directed cycles.

## 1. Exact module congruence

Let G be a tournament skeleton with distinguished vertex v. Substitute tournament T for v (every original arc between v and another vertex becomes the corresponding uniform complete set of arcs). For j≥1 form the partial digraph G_j by replacing v instead with j *distinct independent twins*: they have the old external directions but no mutual arcs. Let B_j(k) count ordered k-slot directed path covers of G_j, including empty slots. Then
```
P_{G(v→T)}(k) = Σ_j C_j(T) B_j(k).
```

Proof: in every path cover of the substituted tournament, partition the vertices of T into its maximal consecutive nonempty internal runs, which are an unordered directed path cover of T. Contract each of these runs to a distinct twin. No two twins can be consecutive because the two runs would then be just one maximal run. The compressed cover is a k-slot cover of G_j. Conversely choose any j-path unordered cover of T, identify its j runs with the distinct twin labels using one canonical fixed ordering of the paths, then expand the compressed cover. The arcs to and from other vertices are uniform and the internal runs are directed. The process is reversible. Thus each unordered j-path cover contributes the same B_j(k), without additional factorial.

Consequently equality of vacancy polynomials is a congruence for **every tournament module substitution**. Any two tournaments with identical P_T can replace each other in any module in any skeleton, retaining the entire path-cover distribution and HP, regardless of their internal graph differences. The size-five masks 8 and10 from the [ten-converse-class dictionary](https://github.com/eliottcassidy2000/math/blob/787e2e983ca082abfbeed7af24c72805788ec2c6/research/tournament-prime-local-correlation-k4-k5-exact-dictionary.md) have equal V but different strong-four counts. No amount of replacing them as a module can distinguish their HP contribution. This is an exact structural quotient, not merely a finite coincidence.

## 2. One back-edge cone: explicit positive transfer

Add two vertices s,t with s→T→t, but reverse their direct arc to t→s. Write B(T) for this graft. Then the entire slot polynomial transforms as
```
P_{B(T)}(k)= k² P_T(k) − k P_T(k−1) + k P_T(k+1).
```
If t→s is not used consecutively inside a path, s must begin its path and t end its path. Choose their slot labels independently: k² choices. The k invalid placements in which both choose the same empty slot contribute k P_T(k−1) and must be subtracted. If t→s is used consecutively, choose its slot (k choices); the old vertices on either side form two independently labeled path slots, plus the other k−1 unchanged slots, totaling k+1 slots of T. This gives kP_T(k+1). These are disjoint exhaustive cases. Thus the vacancy polynomial, with k denoting vacancies rather than the absolute modulus, transforms as
```
V_{B(T)}(k)=k² V_T(k) − (k−1)V_T(k−1)+(k+1)V_T(k+1).
```
Adding an ordinary universal source or sink instead multiplies V_T by k, preserving HP.

The falling-factorial transfer is *positive* even though the evaluation formula contains subtraction. For each source coefficient C_j the new cover basis contribution is
```
(k)_(j+2) + (2j+1)(k)_(j+1) + j(j+2)(k)_j + j(j−1)(k)_(j−1).
```
It follows by expanding k²(k)_j, using k(k−1)_j=(k)_(j+1) and (k+1)_j=(k)_j+j(k)_(j−1). This four-band operator is integer and nonnegative, including j=1 at the boundary.

At k=1:
```
HP(B(T)) = 3HP(T) + 2 C_2(T) = HP(T)+2 V_T(2).
```
As a special case over a transitive n-vertex carrier, the graft gives 2^n+1, the one-back-edge cyclic family.

## 3. Hamilton-path counts alone reconstruct the full module register

For r=0,...,n−1, measure H_r=HP(B^r(T)). In the positive transfer, the only way for input C_j to contribute to final cover number1 is to lower its index by at most one per graft. Thus H_r involves only C_1,...,C_(r+1). The coefficient multiplying C_(r+1) is the unique path of r down-steps:
```
prod_(j=2)^(r+1) j(j−1) = (r+1)! r!.
```
The map (C_1,...,C_n)↦(H_0,...,H_(n−1)) is triangular with this nonzero exact diagonal. Therefore these n Hamilton-path counts reconstruct the entire path-cover polynomial over Q (and recover its integer coefficients when the measurements are actual). No even-order ambiguity in the cyclic descent read persists.

Combining with the first theorem, the following two statements are equivalent for tournaments T,T':
- All module substitutions of the same skeleton have equal HP.
- The first n iterated back-edge cone Hamilton counts agree, and hence P_T=P_T', for tournaments of order n.

This is an operational K4/K5 metagraph quotient. Once the right polynomial register has been retained, adding more perspectives through arbitrary modules cannot distinguish equal registers; conversely a tiny repeated two-vertex gadget exposes every missing coefficient. Rounds are needed only to transport one new coefficient at a time. The subdivision resembles the marked integral automorphism-tower and successive Ferrers carry work, but the claimed theorem concerns tournament path partitions exactly. It is a new constructive route toward Chan–Pak, not yet a proof that all large odd counts are realized.
