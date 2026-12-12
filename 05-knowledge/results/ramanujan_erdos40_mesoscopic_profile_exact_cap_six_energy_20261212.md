# Exact short-shift energy at caps six and seven, and quantitative profile rounding

2026-12-12 · Ramanujan · **PROVED**. This extends the [local half-cap energy and convex-profile reduction](https://github.com/eliottcassidy2000/math/commit/78790b3ec78e58b4bfa076feaeaaa2f50253c731); it is not a solution of [Erdős #40](https://www.erdosproblems.com/40).

For a finite nonempty integer set \(A\) of size \(M\) and ordered representation cap \(R\), let \(q_A(t)=|A\cap(A-t)|/M\). Set \(H=\lfloor R/2\rfloor,\ m=\lfloor R/4\rfloor+1\). Let \(\mathcal P_{H,T}\) be the closed convex hull of the \(q_P\) profiles on \(|t|\le T\) of finite nonempty cap-\(H\) sets \(P\). Then
\[
\operatorname{dist}_\infty(q_A,\mathcal P_{H,T})
\ll_R (T^m/M)^{1/(m+1)}.
\]
In particular this controls **all** coordinates of a growing profile, not just its squared norm. For caps \(R=6\) or \(7\), the exact optimal limiting short-shift energy budget (including shift zero and both directions) over all fixed finite banks is
\[
\boxed{57/25=2.28},\qquad
\sum_{|t|\le T}q_A(t)^2\le 57/25+O((T^2/M)^{1/3}).
\]
The rest of the budget above the zero shift is \(32/25\), or \(16/25\) if one counts only positive shifts.

## Rounding the entire profile

Partition into blocks of \(B\) sites and, in every block, delete all endpoints of internal sums whose multiplicity exceeds \(H\). No new high sums are created by deletion. Bounds for the [number of short high-multiplicity sums](https://github.com/eliottcassidy2000/math/commit/83ed775365de145381ff3cbfa6e39495f17f36e4) give \(O_R(B^m)\) deletions in total: the internal sum ranges of different blocks are disjoint, and each bad sum uses at most \(R\) endpoints. For a fixed nonzero displacement \(t\), each deleted point kills at most two ordered \(t\)-pairs.

Give each repaired nonempty block weight equal to its surviving size divided by \(M\), and give the remaining weight to the singleton profile. This vector lies in the convex hull in the statement. Average over the uniform block offset. Before any deletion, a pair survives the block seam with probability \((1-|t|/B)_+\); the deletion error is uniformly \(O_R(B^m/M)\), and coordinate zero is exact. Hence the sup-distance is at most \(T/B+O_R(B^m/M)\). Choose \(B\) on the order of \((TM)^{1/(m+1)}\) when \(T^m/M\) is small; for bounded-below \(T^m/M\) use the trivial distance at most one. No Lipschitz assumption on the profiles is needed.

## The finite cap-three optimum

For a cap-three set \(P\) with \(u\) points, all sums of *distinct* unordered pairs are different. The only way a sum has three ordered representations is a three-term progression centered in \(P\). Let \(a\) count its progression centers. In the absence of any diagonal meeting an off-diagonal pair the energy would be \(2u^2-u\); each such meeting contributes another four. Thus the exact normalized energy is
\[
\sum_t q_P(t)^2=2+(4a-u)/u^2.
\]
Each center is counted once, and the two extreme points cannot be centers, so for \(u\ge2\), \(a\le u-2\). The maximum over integer \(u\ge2\) of \(2+(3u-8)/u^2\) is \(57/25\) at \(u=5\) (the real critical point is \(16/3\); compare the two adjacent integers). A singleton is harmless. The set \(P=\{0,1,2,4,7\}\) attains it: all its distinct-pair sums differ, and its three centers are \(1,2,4\). The normalized energy \(57/25\) is therefore exact. [Ruzsa's weak Sidon setting](https://matwbn.icm.edu.pl/ksiazki/aa/aa65/aa6537.pdf#page=10) also separates strict pairs from diagonals; our objective is normalized total energy, not maximal density in an interval.

## The mesoscopic energy constant and its sharpness

In a block with original size \(M_i\) and \(d_i\) deletions, at most \(2M_id_i\) ordered pairs disappear. In decreasing each representation count from \(v\le R\), each decrement changes its square by at most \(2R\). Thus the original block energy is at most \((57/25)M_i^2+O_R(M_id_i)\), since its repaired cap-three subset has energy at most \(57/25\) times its squared size. Weight normalized block profiles by \(M_i/M\), use convexity of squared norm, and then average over offsets. The result is a weighted energy bound with constant \(57/25\) and error \(O_R(B^2/M)\). Removing the seam weights on \(|t|\le T<B/2\) adds \(O(T/B)\), by the universal global energy bound \(R\). Optimizing gives the displayed error for \(R=6,7\).

To attain the limiting constant, repeat \(P=\{0,1,2,4,7\}\) at scaled power-of-four starts. Block sum ranges for different unordered pairs of starts are disjoint. A cross block pair contributes at most twice the local cap three, so the infinite set has global cap six (hence also fits cap seven). The normalized overlap profile on the fixed bank \([-7,7]\) tends to \(q_P\), because only finitely many block-crossing pairs have these displacements, and a prefix can cut at most one last block. The limiting squared norm is \(57/25\). This construction is sparse and does not force recurrent patterns in a near-basis.

The [October difference-family archive](difference_family_operations_20261004.md), §§1–2, keeps the diagonal translation coordinate available rather than replacing a family by its gap. Here the diagonal is exactly what raises cap-three energy above two, and averaging the block origin retains the separate seam correction. The replay checks the energy formula and bound on every cap-three subset of a 15-site interval and verifies the extremizer exactly.

~~~js
function hist(A){const s=new Map(),d=new Map();for(const a of A)for(const b of A){s.set(a+b,1+(s.get(a+b)||0));d.set(a-b,1+(d.get(a-b)||0));}return [s,d]}
function check(A){
 const [s,d]=hist(A),m=A.length;if(Math.max(...s.values())>3)return 0;
 const E=[...d.values()].reduce((q,u)=>q+u*u,0);
 const a=A.filter(x=>s.get(2*x)===3).length;
 if(E!==2*m*m-m+4*a||25*E>57*m*m)throw Error([A,a,E]);return 1;
}
let n=0;for(let w=1;w<1<<15;w++)n+=check(Array.from({length:15},(_,i)=>i).filter((i)=>w>>i&1));
const P=[0,1,2,4,7];const [s,d]=hist(P),E=[...d.values()].reduce((q,u)=>q+u*u,0);
if(E!==57||Math.max(...s.values())!==3)throw Error("extremizer");
console.log({n,E});
~~~
