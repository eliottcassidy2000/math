# Erdős #151: the negative-fugacity cycle code and an odd-loop overlap gate

**Proved for the stated class, not the unrestricted conjecture.** Let a legal palette be a red/blue coloring of the edges of a finite simple graph in which no triangle is monochromatic. Put every edge in no triangle in red afterwards. This red graph is triangle-free and hits every nontrivial maximal clique in an edge, hence proves the desired safe-set bound for [Erdős #151](https://www.erdosproblems.com/151). The following gate has no bound on the total number of triangles or crowded edges.

## 1. An exact binary code evaluation

Make the bipartite incidence graph B with a variable node for every physical edge and a factor node for every triangle, joined by its three incidences. Let A_j count even subgraphs of B with exactly j nonisolated triangle nodes (cycle-space codewords). If m is the number of physical edges and t the number of triangles, then the number of legal palettes, before forcing free edges red, is

    Z = 2^m (3/4)^t sum_j A_j (-1/3)^j.

Indeed for independent uniform signs x,y,z, the NAE indicator is (3-xy-yz-zx)/4. Multiply across triangles: choosing one of its three quadratic terms selects two incidences; the expectation survives exactly when every variable is selected an even number of times. A factor node has degree three, so its selected degree is zero or two. This is precisely the binary cycle code of B, not merely the code dimension. Since the incidence count is 2j, this is also the ordinary weight enumerator of that code at i/sqrt(3).

## 2. A genuinely local sufficient condition for positivity

Call a simple cycle of B odd when it has 2l edges with l odd. Suppose every odd cycle is **separated**: no edge-disjoint simple cycle intersects it in a vertex. In particular this holds whenever every odd cycle avoids variable nodes of incidence degree at least four. No bound on degrees away from odd cycles is needed.

Any even subgraph decomposes into edge-disjoint simple cycles. If it contains an odd simple cycle under the separation hypothesis, that cycle is a whole connected component: its deletion leaves another even subgraph, and an intersecting remainder would contain an edge-disjoint simple cycle meeting it. Thus each even subgraph is uniquely a collection of disjoint odd-cycle components plus an even subgraph with no odd simple cycle. Every such remaining subgraph has positive sign since its edge-disjoint simple cycles all have even half-length. Condition on this remaining subgraph E. The available odd cycles are those avoiding E, and the normalized palette sum becomes a sum of positive terms, each multiplied by a hard-core polynomial on an induced subgraph of the odd-cycle conflict graph J:

    I_U = sum_{independent S in J[U]} product_{C in S} (-3^(-l(C))).

Here cycles conflict if they meet in a vertex. Sharing a triangle node forces a shared variable neighbor (two 2-subsets of a 3-set intersect), so it is enough to charge conflicts at physical edges.

A useful, self-contained zero-free test is: assign each cycle C a number 0<x_C<1 with

    3^(-l(C)) <= x_C product_{D~C}(1-x_D).

Then every induced I_U is positive. In fact induction using
I_U = I_(U-C) - 3^(-l(C)) I_(U-N[C])
gives I_U / I_(U-C) >= 1-x_C: delete the neighbors one at a time and use the inductive lower ratios to bound I_(U-N[C])/I_(U-C). This proves positivity and the product lower bound for every restriction. The empty E term alone is positive, so Z>0.

In a K4-free host no 6-cycle exists in B: three triangles pairwise sharing distinct edges would be three faces of a K4. There are also no 4-cycles in B, since distinct triangles share at most one edge. Thus every odd cycle has l>=5. If each physical edge lies on at most **18 odd simple incidence cycles**, take x_C=(2/5)^l(C). A cycle of half-length l meets at most 17l other odd cycles, so the right side of the zero-free inequality is at least

    [(2/5)(1-(2/5)^5)^17]^l > (1/3)^l.

Consequently **every K4-free graph satisfying the separation condition and this local odd-cycle load bound satisfies #151**. Even cycles may be arbitrarily numerous, degrees away from odd cycles arbitrary. More generally if the least odd half-length is g, a uniform load K is sufficient whenever some 0<a<1 has a(1-a^g)^(K-1)>=1/3. For g=3,5,7,9,11 the largest K furnished by optimizing this specific inequality are 4,18,115,805,5925 respectively; these are sufficient thresholds, not necessity or sharp graph counterexamples. Maximize at a^g=1/(1+g(K-1)), or use a=2/5 for the stated 18. The g=3 version applies even with K4s. The condition can be weakened by directly using the weighted neighbor product instead of counting cycles.

## 3. A 3-adic minimum-certificate screen

If B is cubic on both shores (every physical edge lies in exactly three triangles), its shores have equal size t. The upper coefficient A_t is exactly the permanent of its incidence matrix: a full even subgraph has selected degree two on all factor nodes and therefore on every variable node, and its complement is precisely a perfect matching. Thus a palette obstruction requires

    per(B) = A_t = 0 mod 3,

since 3^t times the code evaluation is congruent to (-1)^t A_t mod 3. This is a sufficient *nonvanishing* test, independent of the determinant-extremal arguments for cubic sinks. It is not an equivalence; a multiple of three does not establish any coloring obstruction.

The same screen works for a cubic signed NAE system: use the product of the literal signs on the chosen incidences. The upper coefficient is the product of all incidence signs times the permanent of the signed incidence matrix. More generally, after the exact light-tree contraction, a normalized signed clause of arity k has local polynomial

    (2^(k-1)-1)/2^(k-1) * [1 - (sum of nonempty even literal monomials)/(2^(k-1)-1)].

Averaging leaves exactly the incidence-cycle code of the contracted system, with a sign and one denominator per active factor. Complementary literals must first discharge the clause; duplicate same-sign literals must be normalized. This supplies an exact counting invariant for the mixed-arity boundary rather than only a satisfiability test. Notice the Mersenne denominators: 3 divides 2^(k-1)-1 exactly for odd k. No implication about saturating the fractional Hall load follows just from this denominator.

The independent Fano control has coefficients (1,0,0,28,21,84,98,24), vanishing at -1/3 exactly. It is not a triangle-edge incidence hypergraph of a K4-free simple host. A physical five-wheel instead has A=(1,0,0,0,0,1) and exactly 242 legal palettes. This distinguishes local oddness from its actual canceling population.

## 4. Three older mechanisms that lead to this construction

- [March Zeckendorf-tournament computation](../04-computation/zeckendorf_tournament.py): the nonconsecutive Fibonacci digits and the tournament odd-cycle conflict graph motivate the hard-core polynomial. Here the fugacity is negative, length-dependent, and comes from a literal palette expectation, not the old tournament value 2.
- [July Walsh even-subneedle theorem THM-848](../01-canon/theorems/THM-848-hamiltonian-path-walsh-needle-stalk.md): eliminate monomials with an unpaired physical bit. The present surviving configurations are incidence even subgraphs rather than arc-path forests.
- [September Fano/Hamming/E8 arithmetic-braid replay](../04-computation/experiments/arithmetic_braids2_20260917_fano_code.py): a seven-label incidence code as an exact failure control, not as a supposed geometric instance.

This complements [Weil's thin-patch seam theorem](erdos151-thin-patch-crowded-seam-two-core.md): the overlap gate does not demand two-port patches, and the exact code count retains phase cancellations that a local matching feasibility test discards. It also gives a counting companion to the current light-dual signed-NAE elimination and cubic determinant screen. The unresolved direction is to control unseparated odd cycles or convert a genuinely uncolorable palette into a safe-set certificate without assuming palette existence.

## 5. Exact replay

The following standalone JavaScript counts physical edge assignments and independently computes the cycle code coefficient inventory by choosing 0 or a pair of incidences per factor. On all 28,658 labeled K4-free hosts of orders 1--6 (max eight triangles), the two exact counts agree, even without applying the sufficient overlap test. It also checks the Fano and five-wheel controls.

```js

function audit(m,T){
 const masks=T.map(t=>t.reduce((s,j)=>s|1<<j,0)),A=Array(T.length+1).fill(0);
 function go(i,b,k){if(i===T.length){if(b===0)A[k]++;return;}go(i+1,b,k);for(let a=0;a<3;a++)go(i+1,b^masks[i]^(1<<T[i][a]),k+1);}
 go(0,0,0);
 let count=0;for(let b=0;b<1<<m;b++)if(masks.every(s=>(b&s)!==0&&(b&s)!==s))count++;
 let N=A.reduce((s,a,k)=>s+BigInt(a)*(-1n)**BigInt(k)*3n**BigInt(T.length-k),0n);
 if(BigInt(count)*4n**BigInt(T.length)!==2n**BigInt(m)*N)throw Error("bad");
 return {A,count};
}
let checked=0,maxT=0;for(let n=1;n<=6;n++){
 const P=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)P.push([i,j]);
 for(let g=0;g<1<<P.length;g++){
  const E=Array.from({length:n},()=>Array(n).fill(-1));let m=0;P.forEach(([i,j],k)=>{if(g>>k&1)E[i][j]=E[j][i]=m++});
  let T=[],bad=false;for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++)if(E[a][b]>=0&&E[a][c]>=0&&E[b][c]>=0){
   T.push([E[a][b],E[a][c],E[b][c]]);for(let d=c+1;d<n;d++)if(E[a][d]>=0&&E[b][d]>=0&&E[c][d]>=0)bad=true;
  }
  if(bad)continue;const r=audit(m,T);if(!r.count)throw Error('unexpected');checked++;maxT=Math.max(maxT,T.length);
 }
}
const F=[];for(let a=1;a<=7;a++)for(let b=a+1;b<=7;b++){let c=a^b;if(c>b)F.push([a-1,b-1,c-1])}
const W=Array.from({length:5},(_,i)=>[i,(i+1)%5,i+5]);
console.log({checked,maxT,fano:audit(7,F),wheel:audit(10,W)});

```
