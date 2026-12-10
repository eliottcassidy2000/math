# Optimal obstruction-prime packing for quadratic Habiro comparisons (2026-12-10)

**Proved in the ordinary arithmetic comparison model.** The [arbitrary obstruction-pattern construction](https://github.com/eliottcassidy2000/math/commit/e7221aae38dd373d70424dd86460541e45aece67) uses one prime per maximal face. The exact number of odd rational primes needed to obstruct two or more labels is a matching invariant, with a special four-slot option at 2. This refines the [high-arity construction](https://github.com/eliottcassidy2000/math/commit/d9fd0837b5547803db1a799c51847637a846b89b) rather than repeating its arity separation.

Fix a number field \(K\) with a real place and a requested simplicial complex. Let \(\mathcal F\) be its maximal faces of size at least two, and \(G\) the graph on \(\mathcal F\) joining disjoint faces. Let \(b=4\) if some \(K_w/\mathbb Q_2\) has odd degree, otherwise \(b=0\). For positive rational labels independent over \(K\) realizing the complex, count an odd rational prime whenever at some place above it **two or more labels share the same local squareclass with nonzero self-cup**. The exact minimum of that count is
\[
 \min_{\substack{D\subseteq\mathcal F\\D\text{ pairwise disjoint}\\ |D|\le b}}
 \bigl(|\mathcal F\setminus D|-\nu(G[\mathcal F\setminus D])\bigr),
\]
where \(\nu\) is matching number. This objective does not count private primes that obstruct only one label. If counting *all* rational primes that obstruct at least two labels, including 2, add \(\mathbf1_{D\ne\varnothing}\) inside the minimum. If all labels must be square at 2, simply set \(D=\varnothing\).

## Why there are only two odd slots and four dyadic slots

A rational quadratic self-cup is the Hilbert symbol \((a,-1)\); restriction to \(K_w\) multiplies its Brauer invariant by the local degree. A surviving self-cup therefore requires odd local degree, at which restriction on rational local squareclasses is also injective (use the norm). Thus one rational prime supplies the same obstruction blocks at every completion over it where a self-cup can survive. Its blocks are disjoint because any label has just one squareclass there.

For odd \(p\equiv1\bmod4\) there are no such classes. For odd \(p\equiv3\bmod4\) precisely the two ramified squareclasses have nonzero square, so there are at most two disjoint blocks. At 2 the nonzero self-cups are the four classes of \(2^\epsilon u\), \(\epsilon\in\{0,1\}\), \(u\equiv3,7\bmod8\), by \((2,-1)_2=0\) and the odd-unit Hilbert symbol. Hence at most four disjoint blocks can be read at 2, and none if every degree above 2 is even.

Every requested maximal face must itself be an obstruction block somewhere: the exponent criterion requires it to lie in a block, and a strictly larger block would introduce an unrequested face. Choose one witness prime for each maximal face. The faces witnessed at 2 constitute an allowed \(D\); each odd prime can witness at most two, and if two they must be joined in \(G\). Assigning two faces to one prime therefore saves at most one per edge of a matching. This proves the lower bounds.

## Simultaneous realization attains the packing

Choose an optimizing \(D\) and a maximum matching of the residual graph. Use one odd prime for each matching pair and each unmatched face, each \(3\bmod4\) and with a degree-one place over it (the ordinary Chebotarev choice from the previous construction). Distinguish the two disjoint faces assigned to one odd prime by prescribing square and nonsquare unit parts of their ramified classes. Assign the faces in \(D\) to distinct nonzero self-cup classes at 2.

For each label form its squarefree product of the assigned odd primes where it is to be ramified, multiply by the prescribed \(2\)-valuation factor, and then by a distinct private prime. CRT prescribes the private prime's odd part mod 8 and its unit residue at each of that label's assigned odd primes. Dirichlet gives those primes unramified in \(K\), away from all designated places and distinct. This also makes the labels independent. Use an additional one-face rational witness for each requested isolated singleton if necessary; it has no effect on the objective. A vertex with no requested singleton is given no designated prime, is square at 2, and has private prime \(1\bmod8\), so stays unobstructed. At a private prime at most one label is ramified, so no unrequested obstruction of size at least two occurs. Away from all designated and private primes all labels are unramified, which also rules out extra blocks. The common-local-square criterion now gives exactly the requested complex and attains the formula.

For example, four disjoint edges can all be realized at the single dyadic rational prime when it is visible; no odd prime needs to obstruct two labels. Three pairwise intersecting maximal faces require three separate odd primes if 2 is disabled, but at most two when 2 is visible. With 2 disabled, a perfect matching in the disjointness graph is exactly the condition for halving the number of multivariate witness primes.

## If singleton-only primes also cost: parity plus a dyadic bin

Over \(\mathbb Q\), now count a rational prime as active even if it obstructs just one label. [Euler's odd-prime schedule](https://app.slack.com/archives/C0CR5PHT4LR/p1796929628830419) has an exact extension when 2 is allowed. An optimal schedule consists of one optional dyadic bin of up to four disjoint nonempty faces and any number of odd bins of up to two disjoint nonempty faces. Every maximal face must occur and every label must appear an even number of times, counting the dyadic bin once. Repeated faces in different bins are allowed. Minimize the number of used bins. This is a different objective from the matching formula above.

The necessity of even incidence is Hilbert reciprocity for \((a_i,-1)\) (real invariants are zero). For sufficiency run the same CRT as above. The private prime's residue mod 4 is \(+1\): the odd product contributes \((-1)^{\text{number of odd bins incident to that label}}\) mod 4, and the requested dyadic odd unit part prescribes exactly the same sign by even total incidence. Thus no singleton-only hidden prime is spent, and the resulting active primes are exactly the scheduled ones. If one chooses a class with even 2-adic valuation but nonsquare odd unit part, the dyadic incidence still counts once; it measures the Hilbert bit, not the valuation parity.

For the complete graph complex \(K_8\) (all 28 edges and no triangles), each vertex starts with odd incidence 7. At least four extra face slots are necessary: every vertex needs one additional incidence and any extra face covers at most two. At least 32 slots are therefore needed. Without a dyadic bin this costs 16 odd primes; with one it costs at least \(1+(32-4)/2=15\) primes (14 odd, plus 2). Both bounds are attained. Use the four repeated edges of a perfect matching of the vertices in the dyadic bin, and the remaining 28 distinct edge slots in 14 odd bins. For the odd-only model put those four repeated edges into two additional odd bins. Here is one full deterministic replay; the pairings in this certificate are fixed, not an appeal to a numerical matching algorithm.

```js
const dyadic=[[0,1],[2,3],[4,5],[6,7]], odd=[[[0,1],[2,3]],[[4,5],[0,2]],[[6,7],[0,3]],[[1,4],[0,5]],[[1,6],[0,4]],[[2,7],[0,6]],[[3,5],[0,7]],[[1,2],[3,4]],[[5,6],[1,3]],[[4,7],[1,5]],[[2,6],[1,7]],[[2,4],[3,6]],[[5,7],[4,6]],[[2,5],[3,7]]];
const seen=new Set(), incidence=Array(8).fill(0);
for(const bin of [dyadic,...odd]){
 const v=bin.flat(); if(v.length!==new Set(v).size)throw Error("overlap");
 for(const [i,j] of bin){
  if(!(0<=i&&i<j&&j<8))throw Error("edge");
  seen.add(i+","+j);incidence[i]++;incidence[j]++;
 }
}
if(seen.size!==28||dyadic.length!==4||odd.length!==14||incidence.some(x=>x!==8))throw Error("schedule");
console.log({edges:seen.size,oddBins:odd.length,dyadicSlots:dyadic.length,incidence});
```
