# Equal starts by converse transport, and three positive Pollock axes

## Equal starts and the seven-state carry

Place \(a,P,Q_0,\ldots,Q_{k-1},Q_{k-1}^{\rm op},\ldots,Q_0^{\rm op},P^{\rm op},b\) in the [long backward arc layout](README.md). Let \(\pi\) exchange opposite blocks (and \(a,b\)), and set the other apex row to \(y=1-\pi x\). This makes the full boards converses under \(\pi\), so \(H(x)=H(y)\) by path reversal. On each mirrored pair the signed row \(x-y\) is symmetric, and any symmetric signed row in \(\{-1,0,1\}\) is realizable. Keep anchor rows \(0,1\), prefix row 130 and opposite prefix row 125 in both boards. Apply the same four flips only in the left prefix; its difference-of-gains formula remains valid.

Using seven-vertex blocks with cover counts \((89,1240,8595)\), set \((u,v)=(248,1719)\); using [their eight-vertex source/sink extensions](radix-5157.md), use \((496,5157)\). At left block \(j\), write \((a_j,b_j)=(D_Q\cdot w_j,D_{Q^{\rm op}}\cdot w_j)\). The right contributions cancel exactly if
\[
 b_j=v c_{j-1}-u c_j,\qquad c_{-1}=c_{k-1}=0 .
\]
This follows by reversing the right word and dividing its polynomial by \(v-uz\). It is much less restrictive than requiring \(b_j=0\) separately. After cancellation the actual difference between the two switched endpoints is
\[
 -24\cdot5904\cdot q_2^k\cdot5^{k-1}\sum_{j=0}^{k-1}a_j u^{k-1-j}v^j .
\]
The carry bound is \(|c_j|\le5\) in both cases, by \(|b_j|\le q_3-q_2\) and the recursion. The exhaustive [replay](mirror-carry-and-three-axes.mjs) gives exactly seven states on closed paths, \(0,\pm1,\pm2,\pm3\). From any retained state, the outgoing distinct pairs (next state, forward digit) have **distinct forward digits modulo \(v\)**. Therefore closed paths of a fixed depth are injective into forward readings: read the low residue after dividing by \(u^{k-1}\bmod v\), then recurse from the uniquely determined next state. The count is exactly \((M^k)_{00}\), where \(M_{st}\) is the number of forward labels on the allowed transition \(s\to t\); its entries are printed by the replay. Depths one through five give:
\[
\begin{array}{c|rrrrr}
1719/248&3&33&479&6789&95531\\
5157/496&5&145&4325&126625&3724325 .
\end{array}
\]
Thus a matching origin no longer forces the tiny one-block alphabet at every step. The forward languages are still sparse; this does not prescribe the absolute common starting height.

A first exact example uses \(Q=(80,73,3,5,14,31,60)\). The signed row \((0,1,-1,0,1,0,-1)\) reads 10 on the left and zero on its converse. The common start is 24,678,715,228,239,981; the switched endpoints differ by 1,757,030,400 in magnitude. Toggling a complementary pair of shared contacts preserves both equal starts and that repair, while moving the start by 1,479,911,396,728,086. The replay counts paths with exact integers and both correct anchor orientations.

## Three coordinate axes, using the same unshifted positive indices

For a multiset of indices \(n\ge1\), measure tetrahedra \(T(n)=n(n+1)(n+2)/6\), octahedra \(O(n)=n(2n^2+1)/3\), and cubes \(C(n)=n^3\). The changes in the first three power sums required for the four gain triples below are respectively \((0,2,0),(6,-4,0),(-4,2,2),(1,-1,1)\).
- **\((1,0,0)\):** for \(r\ge2\), use \((r^2-r,r^2-1,r^2+r)\to(r^2-r-1,r^2+1,r^2+r-1)\); expand the power sums.
- **\((0,2,0)\):** shift \((-8,7,7)\); set \(S=b+c,D=b-c,a=(7S+83)/8\). Substitution reduces to \((3S+23)^2-3(2D)^2=52\). Start at \((132,133,6)\), hence norm coordinates \((440,254)\), and multiply by powers of \((2+\sqrt3)^{12}\). The action fixes coordinates modulo 48 and \(D/S\to\sqrt3/2<1\).
- **\((0,0,2)\):** shift \((-5,-5,6)\); set \(S=a+b,D=a-b,c=(5S-42)/6\). The norm is \((2S-9)^2-6D^2=9\). Start at \((69,9,58)\), hence \((147,60)\), and multiply by powers of \((5+2\sqrt6)^4\). This fixes coordinates modulo 24 and \(D/S\to2/\sqrt6<1\).
- **\((0,1,1)\):** shift \((2,2,-3)\); \(S=a+b,D=a-b,c=(2S+9)/3\), with \((S+3)^2-3D^2=-3\). Start at \((8,1,9)\), hence \((12,7)\), and use powers of \((2+\sqrt3)^2\) which fix coordinates modulo 6; \(D/S\to1/\sqrt3<1\).

For two positive indices, write \(s=a+b,p=ab\). Fixed sum and cube sum force \(p\), ruling out the tetrahedron move. The octahedron move would require \(s'=s+6,p'=p+6s+20\), giving cubic change \(-18p-60s-144\ne0\). The cube move would require \(s'=s-4,p'=p-4s+7\), giving cubic change \(12p-21s+20\); equating to 2 yields \((4a-7)(4b-7)=25\). The two positive pairs up to order are \((2,8)\) and \((3,3)\); both give \(p'<0\). One term cannot realize a pure axis because the other functions are strictly increasing. So three positive slots are minimal for each axis. Moreover \(O(n)\equiv C(n)\pmod2\) individually. The first, second and fourth moves generate every integral difference triple with \(O\equiv C\pmod2\) by concatenation and reversal; this is the exact signed-difference lattice, not nonnegative coverage at a prescribed position. The three coordinate families concatenate to nine-term boxes of side lengths \((1,2,2)\). Their seed lower corner is \((884745,3451754,5177422)\).
