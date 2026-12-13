# Gilbreath: disjoint staircases force mergers, and prime separators are scarce

Use half-gaps \(a_i=(q_{i+1}-q_i)/2\), with \(q_0=3\), and \(A(t,i)=D^t(a)_i\) for unsigned adjacent difference. Orange means \(A\ge2\). The [original nested-staircase work](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-NESTED-STAIRCASES.md) permits overlapping pieces. Here each piece is a full top-attached ancestor triangle, no two pieces may share a cell, and an admissible outer boundary must miss each whole piece. This is materially stronger than just containing all orange cells.

## 1. Exact infinite closure and clean cuts

A cell \((i,t)\) has the half-open top interval \(I=[i,i+t+1)\). A full triangle of base \(J\) covers the cell iff \(I\subseteq J\); two full triangles have disjoint cells iff their bases are disjoint. Form the interval-overlap graph of *orange cells*, where overlap must include a top site: touching half-open endpoints do not count. In any disjoint cover, adjacent orange intervals must be in the same tile, and hence so must their entire connected component. Conversely the hulls of the overlap components are disjoint and their triangles cover every orange cell. For an infinite family an unbounded component precludes a cover by finite triangles. When all components are bounded, the component hulls give the pointwise smallest disjoint cover and minimize area. Existence under a prescribed boundary is precisely that every component hull fits. If even edge contact between tiles is forbidden, this criterion is a relaxation, so every impossibility below still holds.

For a hull \([l,r)\) the deepest cell is \((l,r-l-1)\). A weak linear interior \(i\ge c t\) admits the whole triangle iff \(l\ge c(r-l-1)\). A strictly separating boundary requires a strict inequality or an explicit half-grid placement separating the lattice cells from the drawn line. Nothing depends on whether equality on the nominal \(i=3t\) line is allowed in the following impossibility: the forced triangle extends strictly past it.

A cut \(k\) between sites \(k-1,k\) is clean iff no orange interval crosses it. To test that entire crossing region it suffices to test just the rails \((k-1,t)\) for \(t\ge1\) and \((k-t,t)\) for \(1\le t\le k\). Any off-rail crossing cell has both parents crossing, and binary values are closed under the update. This gives one infinite ray and one finite ray for each seam, not an assumption of finite width. Clean cuts separate the forced components.

## 2. The attached prime data rule out both literal slope variants

The two orange height-two cells \((21,7),(24,8)\) have bases \([21,29),[24,33)\); their forced hull already has apex \((21,11)\), which is binary of height one and violates \(i\ge3t\). The whole pictured 159-column, 50-depth crop of 505 orange cells has 19 components of total triangular area **4,174**. The components \([21,36),[37,73),[85,166)\) have 42, 119 and 298 orange generators, respectively (counting every orange cell assigned to the component). The best weak slope through the origin for *that crop's* disjoint hulls is \(17/16\), from \([85,166)\). The finite best slope is not the infinite answer.

Even the unit slope fails on a slightly longer genuine prime prefix. The following orange cells are listed as \((i,t)\):
\[
 (85,4),(88,5),(93,2),(95,2),(96,13),(109,6),(113,6),
 (118,11),(129,6),(135,11),(144,10),(154,7),(160,8),(168,10).
\]
Their heights are \(2,2,2,3,2,3,2,2,2,2,2,2,2,2\). Consecutive bases share a site; together they force a triangle containing \([85,179)\), with deepest cell at least as far left and deep as \((85,93)\). Thus even \(i\ge t\) cannot contain the literal nonoverlapping full triangles on the actual infinite prime array. This does not contradict either of the **pointwise** slope conjectures for orange cells.

A short replay (the archive's half-gap normalization is not shifted by minus one):
~~~js
const ps=[];
for(let x=3;ps.length<=208;x+=2){
 let prime=true;
 for(let p=3;p*p<=x;p+=2) if(x%p===0){prime=false;break}
 if(prime)ps.push(x)
}
const A=[ps.slice(1).map((x,i)=>(x-ps[i])/2)];
while(A.at(-1).length>1){
 const w=A.at(-1); A.push(w.slice(1).map((v,i)=>Math.abs(v-w[i])));
}
const cells=[];
for(let t=0;t<50;t++)for(let i=0;i<159;i++)if(A[t][i]>=2)cells.push([i,i+t+1]);
const C=[];
for(const [l,r] of cells.sort((a,b)=>a[0]-b[0]||b[1]-a[1])){
 const last=C.at(-1);
 if(!last||l>=last[1])C.push([l,r,1]);
 else{last[1]=Math.max(last[1],r);last[2]++}
}
const area=C.reduce((a,[l,r])=>a+(r-l)*(r-l+1)/2,0);
if(cells.length!==505||C.length!==19||area!==4174)throw Error('photo');
const chain=[[85,4],[88,5],[93,2],[95,2],[96,13],[109,6],[113,6],[118,11],[129,6],[135,11],[144,10],[154,7],[160,8],[168,10]];
let r=86;
for(const [i,t] of chain){if(A[t][i]<2||i>=r||i+t+1<=r)throw Error('chain');r=i+t+1}
if(r!==179)throw Error('hull');
~~~

## 3. An unconditional infinite size obstruction on actual primes

This extends the archived [growing orange triangles and overlapping area calculation](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-ORANGE-DENSITY.md). Natural logarithms are used. Write \(L=\log X,\ \lambda=\log\log X\), and \(P_X=\pi(2X)-\pi(X)\). The fraction of clean cuts with the center prime \(q_k\in[X,2X]\) is at most
\[
 \exp\!\left[-\left(\frac1{2\log2}-o(1)\right)\lambda^2\right].
\]
The same bound holds for cuts whose two rails **only through depth** \(R=\lfloor\lambda/\log2\rfloor\) are binary. Consequently the area of any disjoint full-triangle cover of the resulting orange witnesses in this prime band is at least
\[
 P_X\exp\!\left[\left(\frac1{2\log2}-o(1)\right)\lambda^2\right].
\]
This holds whether or not an outer boundary is imposed. It does not rule out infinitely many clean cuts or prove any pointwise orange wedge.

**Counting allowed shapes.** The two rails from depth one through \(R\) involve \(2R\) half-gaps around \(q_k\), with \(K=2R+1\) prime labels \(q_{k-R},\ldots,q_{k+R}\). The span threshold is
\[
 H=\exp\!\left(\frac{\lambda^2}{2\log2}\right).
\]
The sum of spans over all such starts is \(O(RX)\): each prime gap is counted at most \(2R\) times, and the needed adjacent primes lie in a fixed multiple of the interval by the prime number theorem. Therefore the fraction with span greater than \(H\) is \(O(R L/H)\).

For a shorter span, the two central half-gaps have difference at most one, by depth-one binary output. There are \(O(H)\) ways to choose them together. To extend one side from depth \(s-1\) to depth \(s\), the new half-gap enters the depth-\(s\) apex through \(s\) successive absolute folds with all other entries fixed. Every single desired value has at most \(2^s\) preimages; apex 0 or 1 gives at most \(2^{s+1}\). Both rails extend independently outwards for this upper count. Thus the number of ordered offset patterns around the center prime is at most
\[
 O(H)\prod_{s=2}^R 2^{2(s+1)}=O(H)\,2^{R^2+3R-4}.
\]
Extending left rather than right only reflects the finite cone.

**Uniform upper sieve at the needed width.** For one such pattern of \(K=O(\lambda)\) distinct integers of span at most \(H\), the number of center positions in \([X,2X]\) with all translates prime is
\[
 X\exp[-K\lambda+O(K\log\lambda)].
\]
This upper-bound interpretation allows intervening primes and is enough. Here is the scale check for the [archived large-sieve proof](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-ORANGE-DENSITY.md#A-uniform-bound-on-prime-tuples), which originally used a shorter span. Take primes \(z<q<Y\) with \(z=\lambda^6,\ Y=X^{1/(32K)}\). If \(\nu(q)\) is the number of distinct forbidden classes, the squarefree product of local large-sieve weights has logarithm at least \(\sum \nu(q)/q\). Under its normalized weights the expected logarithm of the squarefree denominator is \(\sum (\nu(q)/q)\log q\le 2K\log Y\), so at least half the weight lies below \(\sqrt X\). A collision pair adds at most \(\log H/(z\log z)\) to the loss of the reciprocal sum; all pairs cost \(O(K^2\log H/(z\log z))=o(1)\). Mertens then gives \(\sum\nu(q)/q\ge K\lambda-O(K\log\lambda)\). The arithmetic large sieve at \(\sqrt X\) has numerator \(O(X)\), proving the estimate. This is an upper sieve; it never requires any tuple to be realized.

Divide the shape-count times tuple-count bound by \(P_X\asymp X/L\). Its logarithm is at most
\[
 \log H+(\log2)R^2-2R\lambda+O(R\log\lambda+\lambda)
 =-\lambda^2/(2\log2)+o(\lambda^2).
\]
The long-span bound has the same leading exponent. Among \(P_X+O(1)\) top sites in the band, join those adjacent sites whose seam fails the truncated rail test. Every such failed seam is crossed by an orange witness, so its two sites must be in the same tile. With \(S\) passing seams, there are at most \(S+O(1)\) runs and at most \(S+O(1)\) singleton sites not forced into any tile. Cauchy–Schwarz on the widths occupied inside the band gives an area at least \((P_X-S-O(1))^2/[2(S+O(1))]\). This proves the claimed infinite area lower bound. In particular a putative disjoint decomposition cannot consist of uniformly bounded tiles, or tiles bounded by any fixed power of the logarithm in every sufficiently large band.

## 4. Meaningful additional colors, with exact lost-state controls

The [archived one-eighth odd multiplication wedge](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/micro_macro_descent_atlas_20261205/THE-EIGHTH-WEDGE-AND-THE-CUBIC-COLLATZ-COORDINATE.md) stores centered absolute row/column representatives, with independent sign marks. It is not multiplication acting as Gilbreath evolution. Its natural transferable color for a height \(h\) at odd modulus \(m\) is \((h\bmod8,\ 4^{-1}h\bmod m)\). If the ordered parent difference is \(b-a\), multiply the differences of the two color coordinates by the **integer comparison sign** of \(b-a\). This gives the exact child color. The sign can be omitted only when the residue difference modulo \(8m\) is its own negative. On a certified height cap \(<8m\), the full color recovers the height by the Chinese remainder theorem.

If only centered sign-orbits at the odd modulus are kept, two different nonzero parent residues give possible child orbits \(\{\pm(a-b)\}\) and \(\{\pm(a+b)\}\); they coincide iff one residue is zero, since 2 is invertible modulo \(m\). Thus when both are nonzero the gate's relative residue sign is a real additional mark, separate from the integer comparison. On a graph of such gates a set of relative signs is consistent exactly when their product around every cycle is positive, with one global sign free per component. At the *top* modulo 3, consecutive nonzero half-gaps between primes greater than 3 oppose each other mod 3, because the prime residues must alternate whenever a step changes class. This special relation should not be imposed on folded rows or arbitrary odd moduli.

Actual witnesses in the same unshifted normalization:
- \((19381,19387,19391)\) and \((19603,19609,19661)\) give ordered parent heights \((3,2),(3,26)\). Both parents have identical signed colors modulo 8 and 3; the comparisons reverse, and the children are 1 versus 23.
- \((5081,5087,5099)\) and \((5113,5119,5147)\) give \((3,6),(3,14)\). The parent colors modulo 8 and the parent sign-orbits modulo 5 agree, and the comparisons agree; the children are 3 versus 11, with different sign-orbits modulo 5.

No fixed finite height palette plus the comparison sign can give exact binary/orange survival for unbounded inputs: choose two distinct sufficiently large heights \(b<b'\) of the same color and use the identical other parent \(b-1\). The comparisons agree but the children are \(1\) and \(1+b'-b\). A growing modulus or an independently certified cap is necessary for this scheme. The archived cubic Collatz coordinate \(R(x)=x(4x+1)(2x+1)/3\) supplies a different, genuinely order-sensitive color: on the larger-parent branch \(x\mapsto x-y\), mark a fold *balanced* if the smaller height \(y\ge x/2\). Then \(R(x-y)/R(x)\le R(x/2)/R(x)=1/8+3/[8(4x+1)]\), by monotonicity of the polynomial on nonnegative reals. The shallow fold \(y=1\) has ratio tending to one, so the missing proof is a bound on unbalanced folds of actual prime cones, not just the expression \(1/8\). The low octal bits of the Collatz register alone merely relabel the octal color. This transfers neither a Collatz orbit law nor a descent theorem.

## 5. Square-sum and knight ports

The [October square-sum certificate](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/session32_square_monster_20261023/square-sum/README.md#L121-L166) puts 21 and 24 on the same forced proper cycle at order 24, with 15 and 17 on it as well. The endpoint analysis uses 7 and 23 outside that cycle; at order 21 deleting \(\{5,7\}\) leaves four components. The unique order-15 path has ports 8 and 9: 16 first attaches at 9 and 17 then at 8, both via square sum 25. The [named-port chronology](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/square_sum_ports_20261023/README.md) distinguishes these extensions from order 23's actual two-path join through the forced ear \(2-23-13\). These are graph obstructions about the **actual ports of disjoint pieces**, not transformations carrying the arithmetic triple \((21,7),(24,8)\) into a square-sum identity.

There is also an exact two-move knight test in the geometric chart: the displacement from \((21,7)\) to \((24,8)\) is \((3,1)=(2,-1)+(1,2)\), with the two intermediate choices \((23,6)\) and \((22,9)\). Both are binary 0 on the actual prime array; only \((23,6)\) stays on the allowed side at both steps (the margins \(i-3t\) are \(+5,-5\)). Merely naming a knight route thus records neither a route staying orange nor automatic boundary avoidance. The archived [knight disjoint-interval proof](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/nim39_fraction_dynamics_20261210/KNIGHT.md) similarly separates individually viable components from feasible endpoint joins. In the staircase problem, a way forward after the impossibility is disjoint **strips** or other pieces with marked boundary time traces, rather than treating full cones as independent. Wherever two full ancestor cones must be separated, exact numerical interaction at the interface must still be supplied.


**A constructive replacement with an exact cost.** Cut the array between columns \(k-1,k\) and do not identify clipped left strips with full cones. To evolve a left strip exactly through \(T\) steps, give it the actual right column's time trace \(A(0,k),\ldots,A(T-1,k)\) as boundary data. This works independently of a color legend: the right strip determines the trace, and the left recurrence then agrees pointwise by induction. The same argument composes any finite ordered collection from right to left. There is an information-theoretic sharpness on binary strips: a fixed initial value \(b_0\) at column \(k-1\) produces \(b_{t+1}=b_t\oplus A(t,k)\), so its full length-\(T+1\) trace recovers all \(T\) supplied boundary bits. Every binary boundary word can occur in a finite ambient binary array, by the triangular Pascal inverse on the right-side input words. Thus exact universal interface compression below \(T\) bits cannot reconstruct even that one adjacent output column. This is a typed counterpart to the knight interval's required endpoint phase, not a claim that a proof of binary survival needs to reconstruct every cell. The next reduction is to identify which part of that trace is enough for *retirement*, rather than exact reconstruction.
