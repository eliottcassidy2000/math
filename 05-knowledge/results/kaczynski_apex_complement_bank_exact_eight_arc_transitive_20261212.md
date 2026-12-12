# Complement symmetry doubles the minimum mean bank on arc-transitive tournaments

[Hadamard's four-mask theorem](./hadamard_four_mask_regular_seam_and_sum_of_two_squares_20261212.md) supplies an exact fair mean in a constant-cut, zero-charge core. If the bank must be closed under the physical complement involution, then for **every nontrivial arc-transitive tournament** the sharp answer is **eight distinct masks**, not four. No chosen Paley example is needed for the obstruction.

## Why the arc-transitive orders are 3 modulo 4

For an arc-transitive tournament with n≥3, the action is vertex-transitive as well: every vertex that has both incoming and outgoing arcs lies in both the common tail orbit and the common head orbit, so these orbits coincide. Such a vertex exists at n≥3. Thus each outdegree is (n−1)/2. Also the number lambda of common outneighbors of a vertex pair is constant, since the action is transitive on unordered pairs. Double count the common outneighbors:
```
binom(n,2) lambda = n binom((n−1)/2,2),
lambda=(n−3)/4.
```
Therefore n≡3 mod4.

## The full complement-pair arithmetic

In a constant-cut, zero-charge reader with positive weight, the Hamilton outcome of a mask of size k is H+w k(n−k), and the fair mean has cut part w n(n−1)/4. For a bank of b complement pairs, let r_i=n−2k_i, taking either member of each pair. Matching the mean is precisely
```
sum_i r_i^2 = b n,  with each r_i odd and |r_i|≤n.
```
Modulo eight this requires b(n−1)=0. For n≡3 mod4 one obtains 4|b, regardless of repetitions or which masks are chosen. Four pairs suffice by Gauss's triangular theorem: write (n−1)/2 as three triangular numbers plus a zero and convert them to four odd squares of sum 4n. Choose each r_i positive. If n≥5 they are strictly below n, and each size k_i=(n−r_i)/2 admits at least n distinct choices, so all four pairs can be distinct. For n=3 use all eight masks. This proves the sharp eight-mask statement.

More generally if one starts with any odd-size constant-cut, zero-charge reader (without requiring arc transitivity), the exact minimum number of complement pairs, allowing repeated masks, is:
- if n≡3 or 7 mod 8: four;
- if n≡5 mod 8: two if n is a sum of two squares, otherwise four;
- if n≡1 mod 8: one for a square n, two for a nonsquare sum of two squares, otherwise three.

Indeed the modulus-eight constraint supplies the permitted pair counts. At b=2 the change (r,s) -> ((r+s)/2,(r−s)/2) is Hadamard's two-square criterion. At b=3 with n≡1 mod8, Legendre's three-square theorem applies to 3n≡3 mod8; all three coordinates in its representation must be odd and are below n for n≥5. The four-pair construction covers the remaining cases. This identifies the physical involution's cost separately from the existence of a fair mean.

Archive routes: [the pointwise positive cut rule](./kaczynski_apex_positive_directed_cut_and_binary_interface_20261212.md) fixes the exact response being averaged; [the optimal unchanged-wing overlay](./kaczynski_zeckendorf_55_34_optimal_joint_mask_overlay_1008_20261212.md) demonstrates another case where keeping a symmetry changes the budget; [the cyclic ternary-versus-elliptic pair read](./kaczynski_carousel_paley_second_third_moment_dichotomy_20261212.md) separates the pairwise information from the count of all outputs.
