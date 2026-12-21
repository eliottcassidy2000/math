# Rank-optimal positive ties force a single projected line and a relation circuit

Use the actual [Space From Reason Alone](https://hexagonmath.org/pdf/2612.05419v1) formalization §§3–4, 7–10, 28–29: dyadic participant lists, Participation, and linear comparison constraints on a PSD Gram matrix. This extends [Hadamard's signed-lift tie bound](space-from-reason-exact-affine-rank-ceiling-tie-budget.md), [Euler's common-displacement certificates](euler-moore-cyclic-optimal-ties-shallow.md), and the weighted-tree direction. It is a necessary algebraic classification for every rank-optimal positive-tie certificate, not just the midpoint or moving-subject construction.

Let W be the n−1 dimensional real space of zero-sum coefficient lists. Let actual G be PSD, K=ker G of dimension r>=1, and each of m ties compare Q(v_i)=Q(w_i) with true positive length. Assume this finite record forces rank at most n−1−r. Strict comparisons do not affect the maximum rank (mix any feasible tie-cone PSD matrix into G by a small positive factor). For each choice of signs, K must be contained in the span of v_i−epsilon_i w_i, by the signed-lift projection argument.

## The optimal m=r+1 case

For any selection of signs, the projected vectors bar(v_i)−epsilon_i bar(w_i) span dimension at most m−r=1 in W/K. Each tie has at least one nonzero signed projected vector (true positive lengths). If some tie has two independent projected choices then selecting an independent one against any nonzero choice from another tie contradicts the bound. Thus every tie's two choices lie in the same line, and that line is common to all ties. Consequently the projected v_i,w_i are collinear and have equal nonzero norm, so after independently choosing their signs they are equal. Define
```
z_i = v_i-w_i in K,
h_i = v_i+w_i = alpha_i h + k_i, where k_i in K and alpha_i !=0,
```
for a fixed representative h of the common quotient line. Here signs are an algebraic reorientation of displacement vectors; it need not change which participant is the question's subject.

1. The z_i span K (all zero projected choices).
2. Replacing just z_i by h_i, the span must still contain K and h_i is outside K. Therefore the other r z_j form a basis of K.
3. Thus the r+1 z_i form a full spanning **matroid circuit**, with their one dependence having every coefficient nonzero. No relation is the zero vector.
4. Replacing an arbitrary subset S by the h_i choices: after one h_i direction has been subtracted, the r kernel directions consist of the remaining z_j and the differences h_i/alpha_i−h_l/alpha_l among replacements. They must be independent. In particular the r+1 normalized h_i/alpha_i have affine-independent differences in K.

This applies to any positive-distance certificate with the optimal number of ties, even if constructed with many different subjects, and proves the common projected-line condition is necessary. In a depth-six Moore example its z_i need not all come from differences of two alternatives: after the algebraic sign choice they may also be X+Y−2P, so the bound does not automatically reduce the open far-side question to 63-mass edge circuits. It explains exactly why a generalization beyond formal midpoints is necessary.

For overhead k=m−r in general, the full span of all projected displacement vectors has dimension at most 2k: take an independent basis from the 2m signed columns; it uses at most two per tie, hence contains a transversal of size at least half its dimension. The signed-lift budget bounds every such transversal by k. At overhead1 the stronger common-line conclusion above applies.

## Exact one-matrix reduction at the optimal count

Choose the unique circuit relation sum_i c_i z_i=0, with all c_i !=0. In the splitting W=K direct sum a complement containing h, the tie equations for an arbitrary PSD matrix H have the form
```
z_i^T A k_i + alpha_i z_i^T x = 0,
A = H restricted to K; x = pairing of K with h.
```
Since the z_i form a circuit, a solution x exists (and is unique) exactly when
```
trace(A C)=0,
C = sum_i (c_i/alpha_i) sym(z_i k_i^T).
```
For A positive definite a solution x automatically extends to PSD H by increasing the h diagonal (Schur complement); arbitrary other directions in the complement can be chosen independently. Thus if C is indefinite, or zero, a full-rank PSD solution exists and the certificate fails. If C is positive or negative definite, trace forces A=0 in every PSD solution and we have the desired rank ceiling. If C is singular semidefinite, the remaining exact test is A>=0 supported on ker C, with its solved x(A) required to lie in im A. This latter range constraint is necessary and sufficient for extending that A to PSD H, and may involve another face reduction. This statement does not assume the exposing combination is definite.

In Euler's weighted common-displacement construction, h_i=2h+z_i after scaling, with the same h and a positive weighted dependence. The C above is a positive multiple of sum_i c_i z_i z_i^T, definite on K. This recovers the certificate directly. It is a sufficient special case of the necessary circuit and common-line theorem, not equivalent to all optimal positive-distance records.

The proof is a precise connection of the paper's finite Gram feasibility test, prior tournament circuit/cut dictionaries, and information budget in the Tate sense: even at optimal read count a candidate must carry a relation circuit, not just an arbitrary spanning basis. It also suggests a tractable search on the 57 Moore endpoint: first enumerate inexpensive z_i/h_i pairs with a common projected line, then test the circuit and the one exposing matrix, rather than attempt the full PSD comparison space at once.
