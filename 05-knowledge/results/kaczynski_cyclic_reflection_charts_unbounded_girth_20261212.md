# Connected cyclic reflection charts of arbitrarily large girth

2026-12-12. [Hadamard's noncommutative rail construction](https://github.com/eliottcassidy2000/math/commit/8976f470d1c88869583c23cbab76e1baa6b1f93f) gives unbounded girth for abelian labels. The [cyclic three-rail affine ceiling](https://github.com/eliottcassidy2000/math/commit/b06314adb9a175f2c173c5a69c7d1a42bd115a25) is 22 when the rail maps are globally affine. A bank-dependent CRT shear removes that restriction without abandoning **one cyclic modulus**, full footprint, or connectedness.

**Theorem.** For every odd \(d\ge3\) and every finite target girth, a connected \(d\)-regular bipartite intersection graph of at least that girth occurs as a linear cyclic endpoint-sum chart. All large edges have size \(d\), every physical label lies in two of them, and each used color serves exactly two antipodal fixed centers. There are no auxiliary labels or unassigned sites. No near-Moore order bound is claimed.

## Reflection-preserving connected prime lift

Assume a connected chart on labels modulo \(dM\), where \(M\) is even. Write red sites as \(d f_s(i)+s\), blue sites as \(d g_u(j)+1+u\), with centered rail coordinates \(s,u\in[-(d-1)/2,(d-1)/2]\). The sheet maps for each rail are permutations modulo \(M\); they satisfy \(f_0(i)=i,\ f_s(i)+f_{-s}(i)=2i\), and analogously for blue. A site in common has \(u\equiv s-1\bmod d\) and
\[
 g_u(j)=f_s(i)+w_s,\qquad w_s=(s-1-u)/d.
\]
Every rail matches the two banks bijectively. Simplicity of the intersection graph means those matchings do not create duplicate contacts.

Choose a new odd prime \(p\) coprime to \(M\) and larger than \(d\). Index the new sheet clock \(Mp\) by \((i,z)\in\mathbb Z/M\times\mathbb F_p\), retaining a single cyclic label modulus \(dMp\). For each old red index choose \(a_i\in\mathbb F_p\), and for each old blue index choose \(b_j\). Replace the sheet maps by
\[
 \widetilde f_s(i,z)=(f_s(i),\,z+s a_i),\qquad
 \widetilde g_u(j,w)=(g_u(j),\,w+u b_j).
\]
These maps are permutations, and the opposite rails average to the marked center in both coordinates. Thus the two banks are still genuine reflection partitions. A contact of the old graph lifts by the translation
\[
 w-z=s a_i-u b_j+w_s .
\]
This is an ordinary cyclic voltage lift of the old *intersection graph*. The affine coefficients depend on the old sheet, so the global rail maps are no longer affine in the cyclic index.

Let \(g\) be the girth of the old graph. Each projected cycle of length \(g\) is simple. Along any such cycle, the signed sum of the displayed voltages is an affine function of the \(a_i,b_j\), with a nonzero coefficient at each of its red vertices: the two incident red rails are distinct, so their difference is a nonzero residue mod \(p\). Thus a fixed shortest cycle has zero return voltage with probability \(1/p\) under independent uniform choices. Pick \(p\) larger than the number of shortest cycles. A union bound gives a choice that kills **all** of them. A closed nonbacktracking walk in the lift projects to a closed nonbacktracking walk downstairs, since each matching lifts bijectively at each vertex. No shorter cycle can be created, and none of length \(g\) survives.

The lift is also connected: some old shortest cycle has nonzero return voltage, which generates the whole new prime fiber, and the old graph is connected. Hence every lift still uses one connected physical intersection core.

## Start and iterate

A seed exists for each odd \(d\). Take \(M=d+1\) and, on centered rails, \(f_s(i)=i\), \(g_u(j)=j+u\). The contact shifts are
\[
 \{-(d-1)/2+1,\ldots,(d-1)/2\}\ \cup\ \{-(d-1)/2-1\},
\]
which are distinct mod \(M\); the shifts 0 and 1 guarantee connectedness. Thus it is a simple regular chart. Repeating the prime-lift step raises girth strictly until the target is reached.

At every stage the centers are \(di\) and \(dj+1\) in the same cyclic modulus as the site labels. Their reflection sums are twice those centers. Because \(M\) is even and \(d\ge3\) is odd, these sums collide only for antipodal centers in the same bank; their hubs are disjoint. The reflection fixed sites are exactly the marked centers in those hubs. Therefore ordinary pairs may still be assigned their endpoint sums modulo the *actual* order of the full chart, and all physical labels are used. The improvement over a noncyclic algebra model is that the whole footprint is a single ordinary integer cyclic interval with a connected contact graph.
