# One physical row or column failure: sharp opposite-observer banks and the two theta carriers

**Proved.** In the one-opposite-observer split-board interface of [Shannon](https://github.com/eliottcassidy2000/math/commit/301d8c31793fd9ea92654e22075bf44302d573ae), a fixed quartet bank on a labeled 2-by-n cross rectangle, n≥3, needs **2n+1 reads** to tolerate any one physical bank-label loss while recovering all surviving cells up to common complement. If one row and one column may be lost independently, the exact cost is **2n+2**. At n=2 both costs are 4. The single-loss optima are all subdivisions of a theta graph (three internally disjoint paths with common endpoints). At n=3 the two possible cycle profiles are **(3,5,6)** and **(4,5,5)**.

These are costs for fixed single-observer, marked four-vertex comparisons only. They are not lower bounds for larger cards, extra observers, or adaptive banks. Losing the observer itself is outside the model. No deleted cell is reconstructed. If each report is a norm, use its four-port path predicate as the comparison bit.

## 1. A physical loss is not a report erasure

Cells of the rectangle are vertices of a graph. A quartet reports the XOR of two cells in the same row or column. Draw an edge for each chosen comparison; repetitions are useless for the present noiseless, correlated failure model. Horizontal edges belong to one of the two rail graphs on the common set of n column labels; a vertical edge is a rung. Deleting a physical row or column deletes all its cells and their incident comparisons. The surviving rectangle is determined up to common complement exactly when the surviving comparison graph is connected: each connected component has its own undetectable constant. Arbitrary edge reports on a partially observed graph extend iff their XOR is zero around every observed cycle, and upon consistency there are 2^(c−1) completions modulo complement if the observed graph on the surviving cells has c components.

This is a graphic version of [Fermat's sparse flat-row consistency question](https://github.com/eliottcassidy2000/math/commit/163a059e8f71c3ab5ca12eb56e909811f3e1e9ce), not an identification with its dyadic parity code or a cap-18 result. It is also distinct from [Lagrange's spectral star budget](https://github.com/eliottcassidy2000/math/commit/6ebc5c19c2e3e29b49a6a9ada2de6a5ad01384b8) and [Gauss's adaptive calibration test](https://github.com/eliottcassidy2000/math/commit/438eafd06eed7158d37a3646bc61d7f91caa2284): changing the permitted linear observations would change the lower bound. The graph argument works for actual group-valued relative marks as well (closed walks must have trivial ordered product; one common left multiplier remains per component); only the characteristic-two XOR interface is asserted for the seam norm. The larger-color identities in [the binary flip-board study](https://github.com/eliottcassidy2000/math/commit/196e70c7b2dc25f947b3229e16cdbb3c36ddd5c5) are a reason not to transfer the norm identity to group-valued marks without proof.

## 2. Exact cost and all single-loss optima

Each rail must be connected, since the other physical row can disappear. At least two distinct rungs are required, since a column loss can remove one. This starts the lower bound at 2(n−1)+2=2n. With exactly that many edges both rails are trees and there are exactly two rungs, at a,b. Deleting either rung column must leave both rails connected: only one joining edge remains, and a detached component not containing its endpoint has no exit. Thus a,b are leaves in both trees. Delete any other column q. If either rail disconnects, no component may lack a surviving rung. If both disconnect, each partitions a,b separately, and the two rungs cannot join the two resulting sides. Consequently at least one rail must stay connected for each q. In a tree q is then a leaf. But this observation by itself does not exclude both trees having different extra leaves; the no-rung-component condition does: any non-rung leaf is isolated by deleting its neighbor column. Thus both trees have only the two leaves a,b, are paths, and every other column cuts both. Therefore 2n is impossible.

With 2n+1 edges there are just two allocation cases.

* **Exactly two rungs.** The preceding leaf argument forces the tree rail to be a path with endpoints a,b. Its every interior column disconnects it. The other rail must therefore stay connected after deleting any interior column: if it disconnects as well, each surviving component needs a rung, and only matching rung-to-rung pieces can join. It also stays connected after deleting either rung column, by the single-rung argument. Hence it is a cycle: each vertex has degree at least 2 and the rail has n edges. Conversely any such cycle and any such path work. The theta branches are the two cycle arcs from a to b and the length-(n+1) path through both rungs and the far rail.
* **Exactly three rungs.** Both rails are trees. Any leaf must be a rung (delete the neighbor otherwise), so degree is at most 3. A degree-three vertex would not be a rung, because its three branches would already contain all three rung leaves. Deleting its column gives three singleton rung classes on that rail and a disconnected graph on the other rail as well (the removed label cannot be a leaf). Three matching rungs then cannot connect the different components of the other rail. Thus both rails are paths. In each, the third rung lies between the two end rungs; the two middle rungs must differ (deleting a common middle separates both). Write the upper rung order a,b,c and the lower order a,c,b, with a the common endpoint. For a non-rung q, deleting q on either rail partitions the three rung labels into a singleton and a doublet. The graph is connected exactly when the singled-out labels differ, since the union of the two partitions must connect all rung labels. The only common possible singleton is a. So q may sit in any pair of gaps except **both gaps adjacent to a**. Removing a rung column is safe by the differing middles. This gives all optima, including for example the paths a,q₁,…,q_L,b,c and a,c,q₁,…,q_L,b, where L=n−3.

Both branches of the classification are sufficient also when either row disappears. The n=2 exception is the four-cycle.

The count of labeled optima with two rungs is C(n,2)(n−2)!(n−1)!. With three rungs, take i labels in the upper a-gap and lower other gap, j labels in the lower a-gap and upper other gap, and k labels in neither a-gap. For i+j+k=L the number for a fixed ordered (a,b,c) is
[
rac{L!}{i!j!k!},i!(j+k)!,j!(i+k)!
=rac{L!(j+k)!(i+k)!}{k!}.
]
Multiply its sum by 6 C(n,3). The three theta path lengths in this case are 3+i+j, 2+i+k, 2+j+k.

## 3. Simultaneous losses and a separate absolute bit

When both losses are allowed (at most one of each), either rail must remain connected after any one column deletion. Its minimum degree is at least 2, so each rail costs at least n edges. Column-only losses still require two distinct rungs. Two cycles with any two rungs reach 2n+2; equality forces that form. There are C(n,2)((n−1)!/2)^2 labeled optima for n≥3. If losses were instead guaranteed to be exactly one row *and* exactly one column, there would be no cross-rail requirement, so the cost would be 2n, a different model.

If absolute recovery is needed and a separate mechanism can supply selected actual cell values, two such fixed anchors in distinct rows and columns are necessary and sufficient on top of an optimal single-loss bank. For simultaneous losses, at least two in each row (four total) are necessary and sufficient. These are extra absolute readings, not comparisons or claims about the single-observer norm.

## 4. The 3→5 geometry and the signed triples

At n=3, the cycle-and-path design has theta branches of lengths (1,2,4), giving a triangular and a pentagonal cycle with a common one-edge path, and the six-cycle obtained by their symmetric difference. The three-rung design has branches (3,2,2), giving two pentagonal cycles and their square symmetric difference. These are actual planar cycle carriers, not a tessellation classification. The boundary union of two adjacent dodecahedral faces has branch lengths (1,4,4) and does **not** occur as an optimal single-loss comparison graph: the three-rung case has no unit branch; in the two-rung case its nine edges would force n=4 and hence an obligatory length-five branch.

Orient the three theta branches from the same endpoint to the other. Treat an ordered integer triple as the total path voltages. The cycle reports are pair differences (1−2,1−3,2−3). The two motivating triples give
[
(2,-5,3)longmapsto(7,-1,-8),qquad (-1,5,-7)longmapsto(-6,6,12).
]
Modulo 2 the signatures are (1,1,0) and (0,0,0), respectively. In the three-rung order (3,2,2) the first triple has odd holonomy on both pentagons and zero on the square. In the two-rung order (1,2,4) it has odd holonomy on triangle and pentagon and zero on the hexagon. The second is gauge-trivial on both carriers, even though its *three entries* are all odd. This comparison uses differences, not the sum that gives the triangular single-loop signature. It gives a finite, marked matrix-to-graph dictionary, not an identification of A000568 with the labeled rectangle model and not absolute-shtuka descent.

## Archive draws

1. [Petersen integer conservation](https://github.com/eliottcassidy2000/math/commit/882dc127466b80f4bb1fc76d25a86f6896cf6b51) tracks genuine pentagons under five-address affine matching. Here the short planar cycles are detector supports instead. The adjacent-dodecahedra obstruction makes explicit why short-cycle length alone does not identify the two carriers.
2. [Totient-tail shell bridge](https://github.com/eliottcassidy2000/math/commit/8d365df41273a6e628d1196ec6b0b71a3c44f73a) separates observable contrasts from a latent integer. Here the common complement is also invisible to all contrasts, with a concrete two-versus-four anchor cost. No probabilistic limit transfers.
3. [Four forbidden mod-six wheel triples](https://github.com/eliottcassidy2000/math/commit/db289d9780ac7dc3e5cbfaef148d151369374611) turns a local deletion into a short boundary test. The exact analogue here is the sole forbidden joint gap assignment, both adjacent to a; the proof uses joined rung partitions rather than a difference recurrence.

## Exhaustive finite replay

Rows n=2,3,4,5 give single-loss budgets 4,7,9,11 and simultaneous budgets 4,8,10,12. The respective counts grouped by rung number are (1,0), (6,6), (72,72), (1440,1320) for two/three single-loss rungs, and 1,3,54,1440 for two simultaneous-loss rungs. The code runs through all candidate edge sets up to the proved upper bound.

```js
function census(n) {
 const E=[];for(let r=0;r<2;r++)for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([r*n+i,r*n+j]);
 for(let i=0;i<n;i++)E.push([i,n+i]);
 const full=(1<<(2*n))-1, rr=[full^((1<<n)-1),(1<<n)-1], cc=Array.from({length:n},(_,i)=>full^((1<<i)|(1<<(n+i))));
 function con(M,A){let seen=M&-M,q=seen;while(q){let b=q&-q;q^=b;let t=A[31-Math.clz32(b)]&M&~seen;seen|=t;q|=t;}return seen===M;}
 const modes=[[...rr,...cc],[...rr,...cc,...rr.flatMap(r=>cc.map(c=>r&c))]], best=[Infinity,Infinity], counts=[{},{}], A=new Uint32Array(2*n);
 function go(j,k,r){if(k>2*n+2)return;if(j===E.length){for(let z=0;z<2;z++)if(k<=best[z]&&modes[z].every(m=>con(m,A))){if(k<best[z]){best[z]=k;counts[z]={};}counts[z][r]=(counts[z][r]||0)+1;}return;}
 go(j+1,k,r);let [u,v]=E[j];A[u]^=1<<v;A[v]^=1<<u;go(j+1,k+1,r+Number(u<n&&v>=n));A[u]^=1<<v;A[v]^=1<<u;}
 go(0,0,0);return [n,best,counts];
}
for(let n=2;n<=5;n++)console.log(JSON.stringify(census(n)));
```
