# The first column surpluses in prime-frontier mixtures have an exact additive dictionary

Continue [the Eulerian cosine bound](https://github.com/eliottcassidy2000/math/commit/d0411c5f85af12830db97ee1ca86610cc8ae649d) and [the one-collision column calculation](https://github.com/eliottcassidy2000/math/commit/7dc0b8b8e6558618848b3bd213347e8461d2761f). For the first two ways of losing two output symbols, column-boundedness is an exact statement about the positions of those symbols. It is independent of which input points map to them.

Let \(k_x\) be the output fiber sizes of one slice over \(\mathbb F_p\), \(p\) odd, and set \(d_x=k_x-1\). For a nonzero folded increment \(h\), the column excess over \(p\) is
\[
 c_h=\sum_x d_xd_{x+h}.
\]
Indeed the column counts exactly the unordered output pairs of separation \(\pm h\), with multiplicities \(\sum_x k_xk_{x+h}\); the two linear terms vanish.

## Two double fibers and two missing outputs

For \(p\ge5\) write the doubled positions as \(A=\{a,b\}\), the missing positions as \(B=\{c,d\}\). Each supplies one positive copy of its internal separation, and the four cross pairs supply four negative copies. Thus column-boundedness is exactly multiset cancellation of the two internal separations by the cross separations.

Up to affine rescaling and swapping doubled with missing labels, the **only** column-bounded profile is
\[
 A=\{0,1\},\qquad B=\{-1,-3\}.
\]
In particular the two internal gaps are forced into the ratio \(1:2\) in folded units. To prove this, normalize \(A=\{0,1\}\). Its unit separation can be canceled only by a missing point at \(-1\) or 2. Reflect about \(1/2\) if necessary and take \(B=\{-1,t\}\). To cancel the second internal separation \(\pm(t+1)\), it must equal one of the four cross separations \(\pm1,\pm2,\pm t,\pm(t-1)\). After excluding overlaps, the possible values are \(t=-2,-3,-1/2\). The value \(-2\) makes both internal separations unit, and there is only one cross unit, so it fails. The other two pass. Swapping roles of \(A,B\) in the \(-3\) case and applying an affine normalization gives exactly the \(-1/2\) case.

For a fixed doubled pair and \(p\ge7\), among the \(\binom{p-2}{2}\) missing pairs, the counts at total positive excess \(\sum_h(c_h)_+=0,1,2\) are exactly
\[
 4,\qquad 4p-24,\qquad \binom{p-2}{2}-4p+20 .
\]
Here \(h\) runs over folded nonzero distances. The first number follows from the two profiles and their reflections. For the second, a cross unit separation occurs for \(2p-7\) missing pairs (those meeting \(\{-1,2\}\)). Of these exactly two have internal separation one and just one such cross edge, so contribute surplus one. Among pairs with different internal separations, \(2p-9\) have a cross unit, and by interchanging the doubled and missing pair the same number have a cross at the other internal separation. Their intersection has size four, so the number canceling exactly one is \(2(2p-9-4)\). Add back the two equal-distance cases. The remaining mass is two. At \(p=5\) the counts instead are \(1,2,0\), since reflections of the balanced profiles coincide.

## One triple fiber and two missing outputs

Normalize the tripled position to zero and the missing pair to \(\{a,b\}\). The only positive column contribution is \(+1\) at \(\pm(b-a)\). It is canceled exactly when \(b-a\in\{\pm a,\pm b\}\), i.e. the support is \(\{0,u,2u\}\) with the triple at the endpoint. For a fixed tripled output there are \(p-1\) such missing pairs, and every other profile has one column surplus of one.

## Exact repair by single collisions

For any aggregate of slices, let \(C_h\) be its excess over the fair column total at distance \(h\). If one is allowed to append single-collision slices, the minimum number that makes the aggregate column-bounded is precisely \(\sum_h(C_h)_+\). Each appended slice has just one unit of negative excess, at the difference of its doubled and missing output; a single affine edit can place this deficit at any desired folded distance. Accordingly the formula is both necessary and constructive. It changes the comparison bank: it does not transfer the Eulerian spectral bound backward to the unbalanced bank without additional work.
