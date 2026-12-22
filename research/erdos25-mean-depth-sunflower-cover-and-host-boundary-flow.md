# Cover-weighted mean depth and the integer boundary flow of a host tree

[Hadamard's exact nested sunflower depth law](https://github.com/eliottcassidy2000/math/blob/1236b71063960caad30a80265aba0af5d7626372/research/hadamard-erdos25-nested-sunflower-exact-cover-ratio-depth-law.md) gives K_h by maximum depth. [Euler's infinite-host-tree rigidity](https://github.com/eliottcassidy2000/math/blob/7f51b68525ecb4e6e9ff8b551f52bb3b84c3fb63/research/euler-erdos25-infinite-host-tree-rigidity.md) uses live rays. These are two different trees; one controls a finite fractional cover, the other describes limiting count identities. Both admit stronger local bookkeeping.

## A sharp-at-integers average depth bound for finite sunflower packets

Use Hadamard's finite tree model with private pairwise-coprime vertex factors, relative fractional cover cost λ_v and relative Haar union mass β_v. At an internal node put s=Σ_child λ_w and define weights α_w=λ_w/s. The **cover-weighted mean remaining depth** H_v is zero at a leaf and
```
H_v=1+sum_w α_w H_w
```
at an internal node. Equivalently select a child at each branch in proportion to its exact relative cover cost and take the expected distance to a leaf.

Write f(x)=1/(1−exp(−1/x)), K_0=1, K_(h+1)=f(K_h), and extend the integer values K_h to a continuous piecewise-linear function k(t) on t≥0. Then at every node
```
λ_v/β_v ≤ k(H_v).
```
The proof is local. As in Hadamard's recurrence,
```
λ_v/β_v ≤ min(1,s)/(1−exp(−s/K_eff)) ≤ f(K_eff),
K_eff=(sum_w α_w/K_w')^(−1),    K_w'=k(H_w).
```
Indeed β_w≥λ_w/K_w' by induction, and −log(1−β_w)≥β_w. The last maximization is achieved at s=1 over positive s. The weighted harmonic mean K_eff is at most the weighted arithmetic mean of K_w'.

Now f'(x)=[1/(2x sinh(1/(2x)))]² lies strictly between zero and one and increases with x>0. Hence f is increasing and convex, but f(x)−x is decreasing. The sequence K_h increases and its successive increments decrease, so its linear interpolant k is concave. Jensen bounds K_eff by k(Σ α_w H_w). Convexity of f on each interpolated interval gives f(k(t))≤k(t+1) (the endpoints map to K_(h+1),K_(h+2)). These inequalities complete the induction. At integer H=h the bound is sharp as a supremum, by the pure-depth saturated examples in the original theorem. No sharpness is asserted for noninteger H.

Thus a heterogeneous packet with a very deep but tiny cover-weighted branch need not pay the full maximum-depth price. In any application of the effective-packet stopping theorem one may use k(H) rather than K_maxdepth as the comparison constant; e.g. a uniformly bounded mean depth gives a uniform effective-cover gate despite unbounded maximum depths across packets. For unbounded mean depths, the earlier linear asymptotic still gives a sufficient summability condition with k(H) in place of the maximum-depth bound.

## The arithmetic host tree has an exact integer flow on its ends

Now use Euler's count model, retaining rigid, locally finite child guards on finite-W addresses, without requiring no infinite live ray. Allow terminal rows either rigid or nonrigid. Fix any common joint limit and an address with both full Haar multiplicity W and delayed multiplicity V finite. The finite visible guard list at each live node gives the exact sum identity in Euler's proof. At a node v put d_v=V_v−W_v≥0 and terminal discrepancy a_v≥0 (finite-prefix domination). Every visible child count is finite, since descendant counts are bounded by the full counts. Thus
```
d_v=a_v+sum_(live children w) d_w.
```
This is a nonnegative integral conservation law on the live tree, with finite initial charge D=d_root. Send the terminal part a_v to that node, and each remaining part down its named child edges. The root charge has a unique interpretation as an integer measure on terminal nodes and infinite live rays: each node cylinder gets mass d_v, and its terminal atom gets mass a_v.

For an elementary proof, at each prefix choose a partition of D labeled tokens into the prescribed terminal and child counts, then follow each token. Each token either terminates at some node or follows one infinite ray. The resulting measure is independent of the arbitrary token labels: terminal masses are a_v and the multiplicity of a particular infinite ray is lim d_(v_n) after its successive vertices, a decreasing sequence of nonnegative integers. This also follows by counting all tokens having that prefix. Two different rays eventually diverge, so at most D distinct rays carry positive mass. Consequently
```
D=sum_(live nodes v) a_v + sum_(live infinite rays γ) lim_n d_(γ_n).
```
The sum over rays has at most D positive terms. If each terminal family is rigid, every finite delayed extra count is exactly the total integer mass sent to infinite live rays, not just evidence that some ray exists. No claim is made for V=∞ on finite-W points, where the finite-token argument no longer applies. In particular the no-live-ray rigidity criterion is recovered, while a surviving uncharged infinite ray is not by itself a mismatch.

For a joint law with V finite a.e. on finite-W points, the mean extra multiplicity of the [annealed tail hierarchy](https://github.com/eliottcassidy2000/math/blob/603b30c82d7bd683fa9bd038af69d21a31904612/research/erdos25-annealed-tail-transform-and-quenched-alias.md) is exactly the expectation of this terminal-plus-boundary charge, possibly infinite. Uniform vanishing of charged boundary mass, not of the entire live boundary, is the arithmetic target. Neither tree theorem alone proves unrestricted #25.

Three archive operations: [the strict Witt lattice face](https://github.com/eliottcassidy2000/absolute-shtuka/blob/910cceea2467e77aea2e234ac43e6d476d3d8b61/sources/effective-ridout-all-depth-switch-slope-and-depth-four-offset.md) motivates keeping the weighted boundary rather than counting only the bulk; [the joint saturation-window pattern law](https://github.com/eliottcassidy2000/math/commit/b05e16357de048aa1365df3f311c28f35604654d) motivates averaging conditional weights rather than replacing them by a bare maximum; [the Collatz first-spill exact odd budget](https://github.com/eliottcassidy2000/math/commit/f5d54e9568204aa2fac704031d16ca93f485d79a) motivates following the same named token through its marked path rather than reselecting a witness at each level.
