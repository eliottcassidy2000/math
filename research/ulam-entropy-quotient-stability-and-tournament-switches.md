# Stability of the mixed-precision entropy quotient

This continues the [exact quotient rigidity theorem](https://github.com/eliottcassidy2000/math/blob/566a880d6a6293fe3dba16b39dc4ce1d27903af9/research/ulam-mixed-precision-common-prefix-subgroup-polygon.md). Near-optimality controls **two different failures**, forgetting the quotient and leaking information within it. They are priced by opposite sides of the same supporting line.

Let X be uniform on a finite abelian group G, with homomorphic marks f_i and nonnegative weights w_i. This can be the n-fold experiment, with the entire vector of a mark counted as one mark. Suppose K is optimal at all three positive or nonnegative prices λ−a, λ, λ+b, where λ>0 and a,b>0. Write Q=X mod K. Define the deficit of an arbitrary randomized report B from the support line at λ by

    E = [Σ_i w_i I(f_i(X);Q) − λ H(Q)]
        − [Σ_i w_i I(f_i(X);B) − λ H(B)].

Then the following **single budget** holds:

    b H(Q|B) + a I(X;B|Q) + λ H(B|X) ≤ E.

In particular, the optimal posterior guess of Q from B has error ≤ 1−base^(−E/b) (same logarithm base as entropy). Within-coset disclosure is ≤E/a, and report randomization costs its own separate term. No alphabet bound or minimum cell size is assumed.

## Proof: preserve the conditional term in convolution

Write F_t(P)=tH(P)−Σ_i w_i H(f_iP), let U_K be uniform on K and put D_t(P)=F_t(U_K)−F_t(P). The subgroup entropy maximum proves D_t≥0 at all three prices. Given a law P, take U of law P and V independently uniform on K. For S=U+V the entropy additivity/change of variables and conditioning steps yield

    D_λ(P) ≥ D_λ(law S) + E_s D_λ(law(U|S=s)).

For S, conditional on its K-coset, the law is uniform on it, and H(S)=log|K|+H(U mod K). Thus D_λ(law S)≥b H(U mod K) by comparison at λ+b. The conditional law of U given S uses only S mod K, so conditioning gives the original posterior of U on that coset. Its entropy is at most log|K|. Comparison at λ−a gives second term at least a(log|K|−H(U|U mod K)). These are additive, not two competing bounds.

Now apply the inequality to X|B and average. Uniformity of X yields H(X|Q)=log|K|. Expanding the support-line deficit gives E=E_B D_λ(law(X|B))+λH(B|X). This proves the budget. For the decoding statement, at each posterior its maximum probability is at least base^(−H(posterior)); Jensen gives the averaged bound. For n replicas the same slope interval works for Kⁿ by tensorization of the support bound, so the three prices do not deteriorate with block length.

## Sharpness and a tournament test

When the inclusive endpoints are actual adjacent breakpoints, all the constants are sharp. Nested optimizers give a coarser quotient that ties at λ+b and a finer quotient that ties at λ−a. At λ, the former pays exactly b times its missing quotient entropy and the latter exactly a times its extra within-coset disclosure. Adding independent noise to Q pays exactly λ times the noise entropy. Thus a breakpoint really can destroy stability on its corresponding side.

For a tournament switch chart, let a binary vertex label reverse an edge iff the endpoint bits differ. The marks f_ij=x_i+x_j determine the switched orientation relative to the base. The invisible gauge is K={0,all-ones}. In the dual, any read subgroup of dimension r contains e_i+e_j for pairs in the same block of the equivalence relation i~j iff i=j or e_i+e_j lies in the subgroup. A block of size s contributes s−1 independent such rows and s(s−1)/2 covered pairs. Disjoint blocks give total coverage ≤nr/2. The whole pair space has dimension n−1 and covers all pairs, attaining this ratio. Therefore for prices 0<λ<n/2 the full switch quotient is forced. The stability inequality bounds the uncertainty about the switched orientation by E/(n/2−λ). This is about one orientation's switching orbit, not all tournament isomorphism or triangle counts.

## Archive transfers and source scope

- [Paley/Golay anchor switching](https://github.com/eliottcassidy2000/math/blob/0de1615015decdc5f46f7997b9b376a1173bc35e/research/golay89-prime-rails-paley-pants-and-ordinal-switches.md): a small change in a named read does not settle orientation structure. Here the read ambiguity in a specified switch orbit is exactly the constant gauge.
- [Near-optimal two-clock reset as an address problem](https://github.com/eliottcassidy2000/math/blob/1c49521c96c530de7af629db7d5014c2892bd000/research/gilbreath-two-clock-reset-sharp-counts-and-uniqueness.md): two directional constraints can price separate losses. The absolute-difference fold is not a group homomorphism, so this entropy budget does not transfer to its prime tail.
- [Project 11 marked divided preimage](https://github.com/eliottcassidy2000/absolute-shtuka/blob/884062885a1245409370b25ff60eef329bd0c8b0/sources/project11-divided-seam-as-marked-preimage.md): on a supplied congruence fiber the budget separates losing the named quotient from a gratuitously finer report. In particular it does not identify a source-selected frame or imply that actual witnesses are uniform.
