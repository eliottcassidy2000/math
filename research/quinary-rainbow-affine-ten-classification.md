# The optimal ten-coordinate quinary menu is two affine slope families

The [exact lower bound of ten](https://github.com/eliottcassidy2000/math/blob/ccd2bc625aab5dfd58e15d14ec621653cb140804/research/quinary-rainbow-menu-exact-ten-matching-shell-argument.md) has a short upper proof without a table of 126 cuts. Take two copies A,B of F₅, mark any vertex of B as the auxiliary vertex, and use the ten matchings
```
x in A -> sx+b in B,    s in {1,2}, b in F₅.
```
Delete the marked vertex to obtain the original five-symbol digit classes (one singleton and four pairs). These are all ten coordinates. In the subclass consisting of complete translation families at two nonzero slopes, the cover works **if and only if the slope ratio is ±2**. This is a classification of this explicit affine subclass, not of all optimal menus.

## A cut becomes a subset transport

For a balanced cut on A∪B, choose the shore meeting A in at most two points; this is unique because |A|=5. Let U be its subset in A, and V the subset in B on the *other* shore. Then |U|=|V|=k≤2. A bijective matching crosses the whole cut exactly when it sends U onto V: its remaining edges then automatically cross in the other direction. Thus the problem has become transport of only three subset sizes. For k=0 every matching works; for k=1 any nonzero slope, with translation, transports the two singletons. For k=2 the only translation invariant needed is the nonzero difference up to sign. There are two such classes, {±1} and {±2}. Slope 1 preserves them and slope 2 exchanges them. Once the difference agrees, translate one endpoint (in the right order) to finish. For general nonzero slope choices the two difference classes can both be reached from either source iff the slopes represent different classes. This proves necessity and sufficiency for the subclass.

The [original valid ten-row witness](https://github.com/eliottcassidy2000/math/blob/8970aa72cd1711f985f1972d7b64c72519b9eb4f/research/rainbow-menu-matching-cut-lower-bound-and-quinary-bracket.md) is exactly this construction up to relabeling. For that witness, label the A side in field-coordinate order as (8,3,2,0,1), and B as (4,5,6,7,9), where 9 is the added mark. The first five matchings have slope 4 and the next five have slope 2, with all translations in each. Their ratio is in {±2}.

## What changes at the next odd size

On any two copies of an odd q-point set, a family of bijections covers every balanced cut iff it can transport every k-subset to every other for 0≤k≤(q−1)/2. For F₇, even **all** affine slopes and translations cannot do this: the three-subsets (0,1,2) and (0,1,3) are not affinely equivalent. The first is a three-term arithmetic progression, and the second has no midpoint among its elements modulo 7. The corresponding cut is missed. Thus the five-symbol solution is small for a geometric reason: differences completely classify the only nontrivial subset size, and the 5→7 transition adds a genuinely three-point orbit test.

These are exact menu statements, not prime-phase viability claims.
