# Overlapping CM levels give a graph at each unit digit

**Result.** The [coprime bipartite graph rule](https://github.com/eliottcassidy2000/math/commit/709fecce6ee3dc14520e40f49231217761bdf822) extends to arbitrary overlaps among the **levels**, and even to levels which do not separate all global units, provided each level satisfies the individual class-separation hypothesis. A missing edge can add a proper nontrivial divisor of the full unit degree. Over \(\mathbb Q(i)\) it can add two instead of four.

Use the [unguarded individual ray readout](https://github.com/eliottcassidy2000/math/commit/51bf80b933a60336d46729d4e454d18cb197edf0). Take \(r\) distinct split conductor primes, each prime to every level \(\mathfrak n_j\); their conductor characters restrict to inversion on \(\mu=\mathcal O_K^\times\), a cyclic group of order \(d\). The level moduli need not be pairwise coprime. Let \(B\) be the compositum of their ordinary ray fields, including any ordinary levels given without observations, \(N=\operatorname{lcm}_j\mathfrak n_j\), and \(F\) the compositum of \(B\) with the selected torsion fields.

For each level \(j\) put \(e_j=|\operatorname{im}(\mu\to U_{\mathfrak n_j})|\), and for each pair put \(e_{jk}=|\operatorname{im}(\mu\to U_{\gcd(\mathfrak n_j,\mathfrak n_k)})|\). For every prime \(\ell\mid d\) and \(1\le t\le v_\ell(d)\):

* \(O_t\) has level vertices \(j\) with \(\ell^t\mid e_j\). An overlap edge \(jk\) is present when \(\ell^t\mid e_{jk}\).
* \(G_t\) adds all \(r\) conductor vertices and the observed edges whose level vertex is present. Write \(c_O(t),c_G(t)\) for the respective component counts, and \(z(t)\) for the number of isolated conductor vertices in \(G_t\). The dependence on \(\ell\) is implicit.

Then the degrees are
\[
 [F:B]=\prod_{\ell,t}\ell^{r+c_O(t)-c_G(t)},\qquad
 [F\cap K_N:B]=\prod_{\ell,t}\ell^{c_O(t)-c_G(t)+z(t)}.
\]
A missing readout at already active ordinary level \(j\) adds the factor \(\ell\) at precisely the depths \(t\) where \(j\) is present and its two endpoints have different components in \(G_t\). Thus it is fully redundant iff they are connected at every depth it reads.

## Actual principal groups and the fixed field

By the [ray exact sequence](https://www.math.ucsd.edu/~csorense/teaching/math204B_W19/Milne_CFT.pdf#page=123), over the Hilbert class field the ambient ray group at \(N\prod_i\mathfrak m_i\) is the product of the conductor unit groups and \(U_N\), quotiented by the diagonal global unit. To fix \(B\), the level restrictions must each be images of global units; write their phases as \(v_j\in\mathbb Z/e_j\). Restricted tuples come from \(U_N\) exactly when their restrictions agree modulo each pairwise gcd. Indeed, at each prime one chooses the largest exponent present, which restricts to all smaller entries by the pairwise agreements; then use CRT across primes. On phases the overlap condition is \(v_j=v_k\bmod e_{jk}\).

Before quotienting the diagonal unit, write the negative conductor phases as \(x_i\in\mathbb Z/d\); they are independent because the conductor factors are distinct and their unit characters are onto. Ordinary-ray triviality has left precisely the overlap constraints. The readout at \(ij\) is \(v_j-x_i\bmod e_j\), so the kernel adds the equality along that edge at all its available depths. The global diagonal shifts all phases together and lies in the kernel, hence does not affect the image index.

For the \(\ell\)-primary piece, equality modulo \(\ell^t\) is equality of the first \(t\) digits. These edge sets are nested as depth increases. At depth \(t\) one can choose the \(t\)-th digit arbitrarily and independently on each component of the depth-\(t\) graph, without disturbing earlier digits. This counts the ambient and kernel digits and proves the first formula. Adding a readout merges exactly the connected components stated above, proving the missing-edge formula as a field-degree statement.

For the intersection, restrict the kernel to the level phase coordinates, then quotient the restricted group by the simultaneous global unit. At depth \(t\) the projection has exactly \(c_G(t)-z(t)\) free digits, one per component containing a level. The ambient level group has \(c_O(t)\) digits. The diagonal-unit contribution cancels in the index. This gives the second formula and the exact fixed-field description. Equivalently, a joined ray field on a subset of the level moduli is recoverable iff its active subset of level vertices is contained in a single component at every depth (a subset of size at most one is automatic). For coprime unit-separating levels the graphs are independent of depth and these statements reduce to the coprime graph rule.

## A partially redundant edge over \(\mathbb Q(i)\)

Let \(\mathfrak p=(1+i)\), \(\mathfrak n_1=\mathfrak p^2(3)\), \(\mathfrak n_2=\mathfrak p^2(7)\). The levels separately distinguish all four units at the odd factors, but on their gcd \(\mathfrak p^2\), \(-1\) reduces to 1 and \(i\) does not. Thus the overlap exists at depth 1 and not at depth 2. Use two distinct admissible split conductors away from \(2,3,7\), for example chosen places above 5 and 13: their cyclic residue-unit groups admit a character restricting to inversion on order-four global units because the order-four subgroup is a direct factor. With two diagonal observations, \(F/B\) has degree 16 and contains no extra part of \(K_N\). The opposite edge joins components only at the second depth, adds degree 2, and now recovers the full joined ray field (itself degree 2 over \(B\)). It is neither independent of full degree four nor redundant. The replay counts both the phase-image size and the level-kernel index directly.

```js
const m=x=>(x+4)%4;
function test(es){
 const outputs=new Set, kernel=new Set, allDelta=new Set;
 for(let a=0;a<4;a++)for(let b=0;b<4;b++)for(let v=0;v<4;v++)for(let w=0;w<4;w++){
  if((v-w)%2)continue;
  const ps=[a,b], vs=[v,w], e=es.map(([i,j])=>m(vs[j]-ps[i]));
  outputs.add(e.join(","));
  allDelta.add(m(v-w));
  if(e.every(x=>x===0))kernel.add(m(v-w));
 }
 return [outputs.size,allDelta.size/kernel.size];
}
if(JSON.stringify([test([[0,0],[1,1]]),test([[0,0],[1,1],[0,1]])])!=="[[16,1],[32,2]]")throw Error("overlap example");
```
