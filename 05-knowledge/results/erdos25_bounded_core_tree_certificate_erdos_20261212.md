# Erdős #25: choosing a small co-live core has an exact tree certificate

**PROVED for finite banks.** For every fixed \(b\ge2\), deciding whether there is a core of size at most \(B\) whose co-live overlap components all have size at most \(b\) is NP-complete, even when every prime occurs in exactly two moduli and each pair has just one common prime. In contrast, given the shared prime factorizations (or purchase prices), a forest of pair-owned primes has an exact polynomial algorithm for every \(b\). At \(b=2\), triangle-free support suffices for a weighted matching algorithm. These are extraction results for the [co-live startup criterion](erdos25_co_live_overlap_block_startup_erdos_20261211.md), not lower bounds on the startup of all banks and not a resolution of [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

## 1. Cut a tree or separate a pair

Let \(q_i>0\) and \(a_i\bmod q_i\) describe the tests. Put \(g_{ij}=(q_i,q_j)\) and \(d_i=(q_i,D)\). In chart \(t\bmod D\), test \(i\) is live when \(t\equiv a_i\bmod d_i\). The graph on live nondeterministic tests joins \(i,j\) precisely when \(g_{ij}\nmid D\): a shared prime survives in both quotient moduli if and only if its core exponent is below the lesser of the two test exponents.

Make a static support graph on all tests using \(g_{ij}>1\). For every tree \(T\) on \(b+1\) vertices in this graph, require at least one of the following:

1. **Buy an arm:** \(g_{ij}\mid D\) for some edge \(ij\) of \(T\).
2. **Separate a pair anywhere in the tree:** \((g_{ij},D)\nmid a_i-a_j\) for some pair of vertices \(i,j\) of \(T\), whether or not \(ij\) is a tree edge.

These requirements are necessary and sufficient. If neither holds, the tree's tests are simultaneously live by generalized CRT, since \((d_i,d_j)=(g_{ij},D)\), and every tree edge survives there. Each vertex is incident to a surviving edge, so deterministic tests need no separate rule. Conversely, a chart with an oversized component contains a connected \(b+1\)-vertex subtree. In prime coordinates the separation condition is exactly the purchase of a digit \(p^{v_p(a_i-a_j)+1}\mid D\) at a common prime where this power divides \(g_{ij}\). A discrepancy beyond the common depth can never separate the pair. One can restrict \(D\) to divisors of \(\operatorname{lcm}_i q_i\). For fixed \(b\) the tree check uses polynomially many integer gcd/divisibility operations and needs no factoring or chart enumeration.

A phase-blind graph of residual edges is not exact. Take tests \((q_i,a_i)=(2p,0),(2r,r),(pr,0)\) for distinct odd primes \(p,r\). At \(D=2\) the first two are never live together and every chart has at most two connected tests. Ignoring phases leaves a two-edge path there; a phase-blind core for \(b=2\) must buy two of \(2,p,r\), costing at least \(2\min(p,r)\). The ratio is unbounded even with just three tests.

## 2. When each prime has at most two owners

Each shared prime belongs to a unique support pair. An aligned pair (one with \(g_{ij}\mid a_i-a_j\)) can be made unusable as an arm only by buying the full \(g_{ij}\). A discrepant pair can be made unusable more cheaply by buying the least single separating power; full purchase cannot improve on separation, since an edge between tests that are never co-live is never needed. The resulting price is
\[
 w_{ij}=\min\bigl(\{g_{ij}\}\cup
 \{p^{v_p(a_i-a_j)+1}: p^{v_p(a_i-a_j)+1}\mid g_{ij}\}\bigr),
\]
with the set of separating powers empty for \(a_i=a_j\). In the discrepant case a minimum action can always use a separator (including at equality). Different pairs use disjoint prime sets, so any purchase subset costs the product of its prices. To see that this loses no optimal core, mark every pair whose gcd the core bought or whose phases it separated. Replace the portion of the core on each such pair by its least action and drop all other digits. In each witness constraint, an arm cut may turn into a pair separation, but still kills the witness, and every preexisting separation survives as a separation of the same pair. Private primes do not occur in any witness.

Equivalently, select purchases hitting each tree constraint, whose eligible choices are its edges and all discrepant vertex pairs. For \(b=2\) each witness is a wedge and its eligible list consists of its two arms plus its opposite pair if that pair is discrepant. If the support is triangle-free (or just has no discrepant edge in a triangle), the third purchase is never available. Then the unpurchased edges must be a matching, and the exact answer is \(\prod_{ij}w_{ij}\) divided by the maximum product of prices on a matching. Weighted matching with \(\log w_{ij}\) is polynomial in the bit lengths as well: all products divide \(P=\prod_{ij}w_{ij}\), distinct product-log values differ by at least \(1/P\), and polynomial-bit approximations of each logarithm to absolute error below \(1/(4P(1+|E|))\) preserve strict comparisons of matching weights.

For forest support, any surviving connected vertex set induces the same tree in the original support, so no opposite-pair separation can kill that witness. We must delete weighted edges until every remaining tree has at most \(b\) vertices. Root each original component. At vertex \(v\), keep a table of the least purchase product for each possible size \(s\le b\) of the surviving component through \(v\) within its processed subtree; every other component must already be valid. Merge a child by either cutting its incident edge (multiply by its price and the child's unconstrained optimum) or keeping it (multiply the two costs and add through-root sizes). The singleton starts at size 1 and cost 1. This uses \(O(nb^2)\) integer product/comparison operations once the prices are given. With shared prime factorizations the prices are immediate. The matching algorithm likewise assumes prices are given or the shared factors are provided with their prime factorizations.

## 3. Hardness for every fixed \(b\ge2\)

First encode an arbitrary purchase graph \(H\) on a complete support. For each pair \(ij\) take a distinct prime \(p_{ij}\) and an assigned depth \(h_{ij}\ge1\); use the common factor \(w_{ij}=p_{ij}^{h_{ij}}\) in the two moduli and nowhere else. Prescribe the two local residues \(0\) and \(p_{ij}^{h_{ij}-1}\) in either fixed order; combine prescriptions by CRT within each modulus. Below full depth the phases agree, and at full depth the pair is separated. Thus \(H\), the graph of purchased pairs, is exactly the graph of CRT conflicts on a set of tests. Every independent set of \(H\) is co-live on some chart, where it is a clique of private overlaps if it has at least two vertices. Every chart's live set is independent in \(H\). The core is feasible exactly when the complement of \(H\) has no \((b+1)\)-clique. The distinction between the last digit and the first digit is crucial: assigning phases 0 and 1 with \(h_{ij}>1\) would not encode these prices.

Reduce from vertex cover on triangle-free \(G\). This restriction is NP-hard: replace each edge of an arbitrary vertex-cover instance by a three-edge path with two private internal vertices. A cover of the old graph extends at cost one additional vertex per path. Conversely, a cover of the subdivision has at least one internal vertex per path and at least two if both original endpoints are absent. Adding one original endpoint for each uncovered original edge yields a cover of the old graph. The optimum therefore increases by exactly the number of original edges, and the new graph is triangle-free. The starting vertex-cover hardness is Karp's NODE COVER (in [Reducibility Among Combinatorial Problems](https://people.seas.harvard.edu/~madhusudan/courses/Fall2020/Lectures/L19-after.pdf)).

Join \(G\) to a clique on \(b-1\) new vertices, and designate one of them \(s\). Give three purchase prices in the complete support:

- all nonedges of the join are **tiny**;
- edges from \(s\) to original vertices are **medium**;
- all other edges of the join are **unaffordable**.

The \((b+1)\)-cliques of the join are exactly the new clique together with the endpoints of a \(G\)-edge. Each such clique can only be hit on one of its two medium spokes. Purchasing the spokes of a vertex cover and every tiny pair is feasible. Conversely, in every feasible core below the budget, its purchased spokes form a vertex cover, even if some tiny pairs were not purchased.

For exact integer budget encoding, select the first \(\binom{|V(G)|+b-1}{2}\) primes (polynomially many and polynomially bounded). Choose integer \(L\) large enough that both their maximum and their product are at most \(2^L\), and set \(J=(|V(G)|+2)L\). Tiny prices are the primes. Give each medium pair the first power of its prime exceeding \(2^J\), so its price is at most \(2^{J+L}\). For cover size \(k\le |V(G)|\) set the budget to \(B=2^{k(J+L)+L}\); give each unaffordable pair the first power exceeding \(B\). Products of all tiny and at most \(k\) medium prices fit, whereas \(k+1\) medium prices alone exceed \(B\). All encoded quantities have polynomial bit length and can be produced by integer arithmetic. Moduli are distinct when the support has at least three vertices, since their sets of prime owners distinguish them. CRT builds residues in polynomial bit complexity. The tree certificate proves membership in NP. This proves the stated finite hardness; it does not force a large core on natural density instances nor rule out non-core counting methods.

## 4. A core-free count on the hard instances

The hardness construction makes the *original* congruences pairwise incompatible. In particular no integer has two actual hits, despite the complete support graph at core \(D=1\). The optimization difficulty is real, but these are analytically easy input banks. More generally, let \(C_s\) count \(s\)-cliques in the graph that joins tests with **compatible full congruences**, that is, \(g_{ij}\mid a_i-a_j\). This is a different graph from residual overlap. For quota \(j\ge1\), the discrepancy from Haar mass times interval length for the raw count is bounded by
\[
 \sum_{s\ge j}\binom{s-1}{j-1} C_s .
\]
For the delayed count in an interval of positive integers (test \(i\) starts at \(n\ge q_i\)) the same bound with factor two holds. Indeed, invert the Boolean threshold in the binomial basis:
\[
 1_{\{N\ge j\}}=\sum_{s\ge j}(-1)^{s-j}\binom{s-1}{j-1}\binom Ns .
\]
Generalized CRT deletes every nonclique. A clique contributes one progression of period \(\operatorname{lcm}_{i\in S}q_i\), with raw count error at most one. Its delayed start can remove at most one positive progression site because \(\max_{i\in S}q_i\le\operatorname{lcm}_{i\in S}q_i\). The same Haar term therefore works for both counts. This does not beat the startup theorem for dense compatibility graphs, but it avoids computing a core entirely when few compatible faces survive. As a check, for an infinite bank with full compatibility clique number bounded by \(K\), finite-bank expected raw load is at most \(K\), so \(\sum_i1/q_i\le K\). For \(n\le X\), each delayed congruence has at most \(2X/q_i\) hits (zero if \(q_i>X\)). The usual convergent-reciprocal tail argument then gives even ordinary density for the avoidance set in this restricted regime.

## Exact checks

The replay below uses Node with no dependencies. It checks all unweighted pair-owned panels on four vertices (absent, aligned, opposite; paired with all legal choices of purchased pairs), comparing the wedge certificate with actual chart incidence. The three symbolic readouts of a purchased prime are its zero phase, its nonzero phase, or neither; for an aligned pair the latter two reads are equivalent. The second loop exhausts triangle-free graphs on five labeled vertices, all spoke masks, and \(b=2,3,4\). It compares clique avoidance after buying the tiny pairs against vertex cover. These checks are separate from the proofs and do not assert a statistical or logarithmic-density limit.

```js
const edges=n=>Array.from({length:n},(_,i)=>Array.from({length:n-i-1},(_,j)=>[i,i+j+1])).flat()
const E=edges(4), pos=(a,b)=>E.findIndex(([i,j])=>i===Math.min(a,b)&&j===Math.max(a,b)), T=[]
for(let a=0;a<4;a++)for(let b=a+1;b<4;b++)for(let c=b+1;c<4;c++)for(const [x,y,z] of [[a,b,c],[b,a,c],[c,a,b]])T.push([pos(x,y),pos(x,z),pos(y,z)])
let cores=0,charts=0
for(let t=0;t<3**E.length;t++){
 const kind=E.map((_,i)=>Math.floor(t/3**i)%3)
 for(let k=0;k<1<<E.length;k++){
  const paid=i=>Boolean(k>>i&1)
  if(kind.some((q,i)=>!q&&paid(i)))continue
  const clause=T.every(([a,b,c])=>!kind[a]||!kind[b]||paid(a)||paid(b)||(kind[c]===2&&paid(c)))
  let bad=false
  function chart(i,alive){
   if(i===E.length){
    charts++
    const deg=[0,0,0,0]
    E.forEach(([a,b],j)=>{if(kind[j]&&!paid(j)&&(alive>>a&1)&&(alive>>b&1)){deg[a]++;deg[b]++}})
    if(deg.some(d=>d>=2))bad=true
    return
   }
   if(!paid(i))return chart(i+1,alive)
   const [a,b]=E[i],x=1<<a,y=1<<b
   chart(i+1,alive & ~(kind[i]===2?y:0))
   chart(i+1,alive & ~(kind[i]===2?x:(x|y)))
   chart(i+1,alive & ~(x|y))
  }
  chart(0,15); if(clause===bad)throw Error([t,k]);cores++
 }
}
const P=edges(5), triples=[];
for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)for(let c=b+1;c<5;c++)triples.push([[a,b],[a,c],[b,c]].map(([i,j])=>P.findIndex(([x,y])=>i===x&&j===y)))
let graphs=0,compare=0
for(let mask=0;mask<1<<P.length;mask++){
 if(triples.some(t=>t.every(i=>mask>>i&1)))continue
 const G=P.filter((_,i)=>mask>>i&1);graphs++
 for(let b=2;b<=4;b++)for(let s=0;s<32;s++){
   const n=b+4, star=5, seen=(x)=>Boolean(s>>x&1)
   const adj=(i,j)=>j<5?G.some(([x,y])=>x===i&&y===j):(i>=5||j!==star||!seen(i))
   const clique=(from,current)=>current.length===b+1||Array.from({length:n-from},(_,i)=>from+i).some(j=>current.every(i=>adj(i,j))&&clique(j+1,[...current,j]))
   if(G.every(([i,j])=>seen(i)||seen(j))===clique(0,[]))throw Error([b,s,mask])
   compare++
 }
}
console.log({cores,charts,graphs,compare})
```
