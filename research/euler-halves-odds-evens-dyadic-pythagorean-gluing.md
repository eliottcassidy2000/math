# Halves, evens, odds: the integer seam of the dyadic Pythagorean triple

The [staircase sum and difference coordinates](https://github.com/eliottcassidy2000/math/blob/536eea2ac430b1e9766359d1f20490a98d98c0e6/07-reflections/perpendicular-line-families.md) and the [Fibonacci-window K4 Pythagorean matchings](https://github.com/eliottcassidy2000/math/blob/c348170fd7158ae032f137b281c82f9bdb1277ac/07-reflections/fibonacci-boxes-farey-and-the-k4-matching-triple-opus-20260728.md) have a common arithmetic operation. The half-grid consists of the two classes 2j/2 and (2j+1)/2. Given integer numerator inputs x,y, take the doubled midpoint and the doubled half-gap, s=x+y and d=x−y. Orthogonality gives s²+d²=2(x²+y²), but the two new registers independently appear unrestricted only if one forgets the seam: an integer inverse exists exactly when s≡d mod 2. Changing the order of the two inputs fixes the midpoint and negates the gap. This is the literal reflection on the staircase after shifting its origin. For opposite-parity coprime inputs u,v, the same two-register operation followed by squaring the complex number u+iv gives the old Euclidean legs u²−v² and 2uv and hypotenuse u²+v²; its quadratic norm identity and the linear midpoint identity are related, not identical.

Here is the all-depth form, in the midpoint syntax of [Space From Reason Alone](https://hexagonmath.org/pdf/2612.05419v1). Fill the leaves of a complete binary tree of height h with integer numerator inputs. For any node v let S_v be the sum of the leaf numerators below it. Record only the root sum S and the difference D_v=S_left−S_right at each internal node. This keeps exactly as many registers as there are inputs. At a node of height j the midpoint reading is S_v/2^j and the signed difference of its child averages, divided by two, is D_v/2^j. The exact energy identity is

    Σ_leaf x² = S²/2^h + Σ_internal v D_v²/2^height(v).

Indeed S_left²+S_right²=(S_v²+D_v²)/2. Apply this at each node or telescope the pairwise midpoint identity. For a Gram form on vector-valued leaves the same calculation works because the mixed terms cancel. This is the tree version of the abstract Pythagorean triple, valid at every node and not just after averaging the whole row.

## The integer seam at every level

From S and D, reconstruct child sums by (S_v±D_v)/2. An integer lift exists iff S_v≡D_v mod 2 at every stage. These are independent acceptance conditions in the reconstruction procedure, but they do not have independent per-level coordinates in the raw data. For example at height two, take S=0, root D=2, and the two bottom D values zero. Every raw reading is even, but the next reconstructed sums are 1 and −1, so neither child passes its parity test.

The exact cokernel of the integer recording map on 2^h leaves is

    ⊕_(j=1..h−1) (Z/2^j)^(2^(h−j−1))  ⊕  Z/2^h.

Proof: write M_h for the recording matrix, M_0=[1]. For each bottom pair use the unimodular input change (x,y)↦(x+y,x). After permuting outputs the recording matrix becomes [M_(h−1)  0; −I  2I]. The −I block can be isolated by integral elementary row and column operations; the remaining block is 2M_(h−1). Thus the invariant factors obey the recursion: adjoin 2^(h−1) copies of 1, and double all previous factors. For h=3 the surviving factors are 2,2,4,8. This shows why knowing all pairwise local parities does not reduce the overlap to an unordered pile of mod-two bits.

These are linear statements for integer numerators. For dyadic participant lists one also requires nonnegative barycentric coefficients and the relevant normalization, and a particular question must pass Participation; the lattice computation does not replace those rules. Likewise the integral seam, by itself, is not a Collatz descent or a statement about the exponent of the separate point–plane overlap. Its role is to identify exactly what a rationally orthogonal change of register can hide when one tries to lift it back to integers.

## Which formal sign symmetries survive the integer lift?

Fix the root sum and allow arbitrary signed permutations of the difference registers within each height. These preserve energy. Such a transformation preserves the integer image exactly when induced by an automorphism of the rooted binary tree on leaves. Its group has order 2^(2^h−1). When every register location is fixed the only surviving sign changes are bottom sibling swaps, giving 2^(2^(h−1)) choices for h≥1.

Indeed conjugate a liftable transformation back to leaf coordinates. It is an orthogonal integer automorphism, hence a signed permutation (an integer unit vector has a single nonzero coordinate). Fixing the root sum makes it an ordinary permutation. A difference row has support exactly the descendants of its node. A signed permutation of the difference rows therefore sends each such support to another at the same height. This preserves the entire hierarchy and is precisely a rooted-tree automorphism. Conversely every tree automorphism permutes the supports and negates a difference exactly when it swaps its two child sets. The count follows by independent choices at internal nodes. If every register location is fixed, all nontrivial descendant sets are fixed as sets and only the two leaves in each bottom pair may exchange.

At height two the four leaves have three possible K4 perfect matchings. Choosing a midpoint chart picks one matching for the two bottom pairs, whose stabilizer has order eight. A top-only sign flip passes the quadratic energy test but cannot lift without exchanging the appropriate lower registers. This is the precise difference between the three unmarked matchings in the archive and one integer comparison chart.
