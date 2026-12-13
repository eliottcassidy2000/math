# Odd-field horn refinements: the cumulative and terminal costs differ

This generalizes [Lagrange’s sharp 8-to-24 cumulative bound](https://github.com/eliottcassidy2000/math/commit/171a9f2978035bc7d99af6873cf0fc415d361096) using the [odd-field unipotent commutator criterion](https://github.com/eliottcassidy2000/math/commit/1efbed7d6536419195b1b5e53340448f9a090d56). No tournament realization of each coset action is assumed.

Let G=PSL₂(F_q), q odd, U the translations, and B its projective point stabilizer. The coarse states G/B are the q+1 points. The refined states G/U number (q²−1)/2. For q=7 these are precisely the 8 and 24 sets. For a nonidentity element, fixing a refined state is equivalent to being unipotent. Every such element fixes exactly (q−1)/2 refined states above its unique fixed coarse point; indeed its conjugate translations all lie in the unique Sylow subgroup at that point, and the fiber is B/U. A split nonidentity semisimple element fixes two coarse points and no refined states.

**For q≡1 mod 4**, any unipotent root admits a fully unipotent infinite commutator tree, so the cumulative loss is zero.

**For q≡3 mod 4, q≥7**, the optimal cumulative number of nodes that fix no refined state through depth d is exactly
```
(2^(d+1) − 1 − [d even])/3.
```
Every node in one optimal tree fixes a coarse state. But there is another single infinite tree with **no losses at every even-depth frontier** and **all nodes lost at every odd-depth frontier**. Thus the asymptotic one-third assertion is inherently cumulative; it gives no positive lower bound along a subsequence of frontiers.

## Two local rules give all these conclusions

Call a nontrivial translation up to conjugacy good, and any nonidentity split semisimple map a split type. No node can be identity because its parent is nonidentity. A good parent cannot have two good children when −1 is not square, by the earlier local theorem. For the constructive rules, normalize such a parent to T_t:x↦x+t and let r be any nontrivial square. Write D_r:x↦rx. With composition from right to left,
```
[T_c,D_r] = T_((1−r)c)
[D_r,(x↦sx+c)] = T_((r−1)c)
```
for any nontrivial square s. Thus a good parent can have (good, split), or (split, split). The latter is possible even in PSL₂(F_7), taking nontrivial squares 2 and 4.

Conversely, every split parent is the commutator of two nonidentity unipotents. Choose a determinant-one lift with eigenvalues e,e⁻¹, e≠±1. For one of the two lifts τ=±(e+e⁻¹), τ−2 is a nonzero square: the candidates are (e−1)²/e and −(e+1)²/e, in opposite square classes. Take h≠0 with h²=τ−2. The upper/lower unipotent matrices [[1,1],[0,1]] and [[1,0],[h,1]] have commutator of trace 2+h², by direct multiplication or the [Fricke identity](https://nzjmath.org/index.php/NZJMATH/article/download/198/78/561#page=43). With two distinct eigenvalues, this lift is conjugate over F_q by an invertible matrix to the desired lift. PGL conjugation preserves PSL and unipotence. No assumption that the two children have a particular order beyond being unipotent is used.

## Cost identity and its frontier counterexample

Set A_d to minimum cumulative cost rooted at a specified good element; let B_d denote the minimum for a specified split element and a lower bound for any bad (not good) type. At d=0, A=0 and B=1. If A≤B, the lower bound for a good parent is A+B because at least one child is bad. It is attained by (good, split). The bound for a bad parent is 1+2A, attained for a split parent with two good children. Thus the difference B−A alternates 1 and 0, and solving this recurrence yields the formula above. At every node the optimizers use only elements fixing one or two coarse states.

Using the other rule, instead choose (split, split) at every good node and (good, good) at every split node. This alternates whole levels. In both constructions one may choose actual group elements recursively using the displayed formulas; then the relations give a homomorphism of Alexander's exterior group as in [Hatcher](https://math.uchicago.edu/~farb/algtop2023/Hatcher.pdf#page=90). Surjectivity onto all of G is not needed for the cost theorem.

**Prime-field surjectivity.** If q is prime, a pair of noncommuting unipotents generates PSL₂(F_q). Conjugate their distinct fixed points to ∞ and 0; powers produce the two full elementary subgroups, and row elimination gives SL₂(F_q). The recursions contain such a pair at the first split parent for q≡3 mod 4, or immediately at the root for q≡1 mod 4. Thus for every prime q≥5 the bounds and frontier example can use surjective monodromy.
