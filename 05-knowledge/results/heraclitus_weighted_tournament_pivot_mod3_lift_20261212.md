# A tournament pivot modulo 3 forgets at most one bit

This extends the [weighted pivot and inverse-cut dictionary](https://github.com/eliottcassidy2000/math/blob/92e3dc48d93a5f5847a272a8b38e43bd62dcf982/05-knowledge/results/tournament_matrix_spine_root_schur_pivot_dictionary_erdos_20261212.md) and [Euclid's unit pivot](https://github.com/eliottcassidy2000/math/commit/376f7d08a66a36761dfe7075f28f670bf37f882f). It separates loss of the integral output from loss of the original cut. This is a labelled local matrix read, not global arithmetic gluing.

For n remaining labels, the exact pivot is W_ij=U_ij+a_i−a_j with U the skew signs of a tournament and a_i in {−1,1}. Give its reduction M modulo 3 the representatives −1, 0, 1. The zero graph has an unordered edge wherever M_ij=0. A cut assigns each vertex to L or Q (a=1 or −1). It is feasible exactly if zero endpoints lie on opposite sides, and every nonzero arc M_ij=1 avoids Q→L. This follows because exact magnitudes 1 retain their signs, while a zero must lift to an arc of magnitude 3 from L to Q. These Boolean constraints also give a linear-in-the-board-size 2-SAT reconstruction.

**Theorem.** Every M in the image has one or two exact weighted lifts. If it has two, their only difference is reversing all zero edges of one connected zero component. That component is complete bipartite, and every external vertex sees it uniformly by nonzero arcs. Each lift in a double fiber has exactly one rooted normalized preimage. Hence at most one adaptive sign query recovers W. A fixed, nonadaptive set of sign positions that always recovers W must contain every unordered pair.

## Proof and criterion

Compare two feasible left sets L,L'. If the exact lifts differ, some zero arc reverses, so both A=L minus L' and B=L' minus L are nonempty. Every edge in A×B is zero: whichever sign a nonzero arc had, it would point Q→L in one of the cuts. Hence all changed vertices lie in one connected zero component. Conversely feasibility forces all vertices connected by zero edges to flip sides together whenever one does. The changed component is therefore exactly A∪B, and its zero graph is complete bipartite. For any external vertex x, the nonzero arcs between x and that component must all point out of x if x lies in L, and all into x otherwise, because each vertex inside changes side.

For fixed L, a distinct weighted lift must toggle one nontrivial zero component. Two different toggles would give two cuts differing in both components, impossible by the preceding argument. A cut that kept the same weighted lift would have to agree on the toggled component (indeed on every zero endpoint), and comparisons against the opposite lift force it to agree outside as well. This proves the claim about the full rooted fiber.

Equivalently, ambiguity occurs precisely when there is a connected nontrivial zero component with complete bipartite zero graph, uniform nonzero incidence from each outside vertex, and a feasible exterior cut induced by those incidences (outside vertices that dominate the component must be in L). Then either orientation of the bipartition is valid. A single query on any zero edge of this component distinguishes the two candidates. For necessity of every fixed queried position, take the ambiguous component to be exactly the two endpoints of the omitted pair, with all exterior vertices on one side and uniform incidence. The two valid outputs differ only on that pair.

At primes at least 5 the four weights −3,−1,1,3 are distinct, so the pivot output itself is always recovered. At 2 all off-diagonal weights reduce to 1. At 3 the obstruction is therefore neither unrestricted ambiguity nor an ordinary cut gauge: it is one reversible complete bipartite zero component.

## Exact count of ambiguous residue boards

On n labelled remaining vertices, let F_c be the number of ways to bipartition c labels into two nonempty unordered parts and orient edges inside each part:
```
F_c = (1/2) sum_{l=1}^{c−1} binom(c,l) 2^[binom(l,2)+binom(c−l,2)].
D_n = sum_{c=2}^n binom(n,c) F_c 2^[binom(n−c+1,2)].
```
Choose the unique togglable component and its unordered bipartition; the cross edges there must be zero. Each outside vertex is independently assigned to L or Q, fixing its uniform incidence to the component. Each outside pair contributes exactly two choices: the two signs if on the same side, or zero versus forward if on opposite sides. There is no overcount by the uniqueness just proved. A uniform rooted normalized input has ambiguous residue with probability 2D_n / 2^[binom(n+1,2)], since each such residue has exactly two preimages.

Direct enumeration of the 33,866 normalized inputs with one through five remaining vertices gives D_n=0,1,12,140,2040. Replay in JavaScript (wrap the body in a function):
```js
function choose(n,k){let a=1;for(let i=1;i<=k;i++)a=a*(n+1-i)/i;return a;}
let out=[];
for(let n=1;n<=5;n++){
 let E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);let M=new Map;
 for(let a=0;a<2**n;a++)for(let u=0;u<2**E.length;u++){
  let w=E.map(([i,j],k)=>2*((u>>k&1)+(a>>i&1)-(a>>j&1))-1);
  let key=w.map(x=>(x+3)%3).join(''),v=M.get(key)||new Map,z=w.join();
  v.set(z,(v.get(z)||0)+1);M.set(key,v);
 }
 let d=0;for(const v of M.values()){if(v.size>2)throw Error('more than two');if(v.size===2){d++;if([...v.values()].some(x=>x!==1))throw Error('multiplicity');}}
 let expected=0;for(let c=2;c<=n;c++)for(let l=1;l<c;l++)expected+=choose(n,c)*choose(c,l)/2*2**((n-c)*(n-c+1)/2+(l*(l-1)+(c-l)*(c-l-1))/2);
 if(d!==expected)throw Error('count');
 out.push({n,inputs:2**(n+E.length),residues:M.size,doubleLifts:d});
}
return out;
```
