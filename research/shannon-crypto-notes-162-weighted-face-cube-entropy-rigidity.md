# Weighted coordinate-face budget and sharp entropy rigidity

Session 214/223. [Source inspiration](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000162-ram-time-in-less-space): three-face history cube. Pure finite entropy geometry.

For any nonempty finite S subset of a product of d>=2 coordinate sets, write t=|S| and P_i=|projection omitting coordinate i|. For weights w_i>0,
max_i w_i P_i >= (prod_i w_i)^(1/d) t^((d-1)/d) = M.
Equality is possible iff S is a Cartesian product and all weighted face sizes are equal. In the uniform d=3 case this gives the cube face law t^(2/3), with no assumption that the original carrier is a box.

**Stability.** Let X uniform on S and let mu be the product of its marginal laws. If every weighted face is <=(1+epsilon)M, then
D_KL(law X || mu) <= d(d-1) log(1+epsilon),
and TV(law X,mu) <= sqrt(d(d-1)log(1+epsilon)/2).

Proof (natural logs): define dual total correlation delta=sum_i H(X_-i)-(d-1)H(X) = H(X)-sum_i H(X_i|X_-i). It is nonnegative by chain rule and conditioning reducing entropy, giving Loomis–Whitney product inequality. Further delta>=I(X_i;X_-i) for each i, since after subtracting that mutual information what remains is the conditional dual total correlation of the other coordinates given X_i, nonnegative by the same proof. Ordinary total correlation TC=sum_i H(X_i)-H(X)=sum_{i=2}^d I(X_i;X_{<i}) <=(d-1)delta. This coefficient is sharp without the face hypotheses: all coordinates equal to a single nonconstant variable give TC=(d-1)H, delta=H. But delta<=sum_i log P_i-(d-1)log t<=d log(1+epsilon). TC is precisely the relative entropy to the product of marginals, then Pinsker gives the stated bound. If exact face equality, TC=0 forces independence; since X is uniform on S its support is a Cartesian product. Converse direct.

For a rectangular box with side sizes a_i, equal weighted face sizes means a_i proportional to w_i (solve w_i t/a_i=M). Thus the anisotropic optimum rescales an ordinary cube. Near-optimal arbitrary carriers need not literally be rectangular, but their uniform measure is quantitatively close to independent coordinates.

Peer tetrahedral gluing and all-prime projective face erasures: total face cost controls correlation exactly in this model, whereas actual arithmetic compatibility requires separate named data. Archive: [all-prime-projective-frame-dual-cube-sharp-one-erasure.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/all-prime-projective-frame-dual-cube-sharp-one-erasure.md); [branch-jet-tetrahedral-face-obstruction.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/branch-jet-tetrahedral-face-obstruction.md); [armstrong-moving-gcd-face-fixed-wheel-null-law.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/armstrong-moving-gcd-face-fixed-wheel-null-law.md). Dual projective cube erasures, branch-jet tetrahedral obstruction, and Armstrong moving gcd faces provide distinct phase-face tests. No RAM simulation or time hierarchy claim is made here.
