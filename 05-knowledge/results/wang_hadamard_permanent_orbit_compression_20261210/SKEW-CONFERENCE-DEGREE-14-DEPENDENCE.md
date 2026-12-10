# Degree 14 adds no independent skew-conference permanent invariant

Let K and K′ be skew conference matrices of the same order N, let C_j=[z^j]per(I+zK), and write Δ for the difference K′ minus K. In the notation of the [octahedron theorem](SKEW-CONFERENCE-OCTAHEDRAL-COEFFICIENT.md),

    ΔC₁₂ = 8 ΔO,
    ΔC₁₄ = −4(N²−49N+540) ΔO
          = −(N²−49N+540)/2 · ΔC₁₂.

Thus knowing the order and the first variable coefficient also determines the degree-14 coefficient. Since all odd degrees vanish, the first place a *second* independent invariant could occur is degree 16. The integer polynomial multiplying ΔO is verified below at orders 20 and 24 by separate permanent calculations. This does not recover the full permanent or settle Wang's conjecture.

## Finish the graph reduction at fourteen edges

Use the partition-Möbius expansion and its degree-two and parallel-pair reductions from the octahedron theorem. Prefer degree-two reductions if available. All terminal simple cores below fourteen edges are universal or octahedral. At fourteen edges a simple even graph of minimum degree four has exactly seven vertices, each of degree four. Its complement is either C₇ or C₃∪C₄. Both have zero signed Eulerian orientation count (30 positive and 30 negative, checked in the small exact replay below). Hence they contribute nothing even before using their matrix homomorphism sums.

Any other octahedral contribution occurs after exactly one edge-removing reduction, because each such contraction or deletion removes two edges. There are seven lift types:

* Add a parallel pair between two existing octahedral vertices. Choose an edge or a nonedge. Only the deletion term gives the octahedron.
* Split one octahedral vertex into two, distributing the four neighbors two per new vertex, and connect the split vertices by a double edge. The two choices are to keep each opposing pair together or to mix both pairs. Only the identification term of the parallel-pair reduction gives the octahedron.
* Add a degree-two pendant by a double edge, add a disconnected double edge, or subdivide one octahedron edge twice. The degree-two contraction contributes −q, −Nq and −q times the original octahedron respectively, where q=N−1. The disconnected case retains one isolated vertex contributing N.

For completeness, if deleting a parallel pair without identification leaves the octahedron and no degree-two vertex initially, both endpoints must have been octahedral vertices. If the identification term gives the octahedron, its split endpoints originally had degree four and lose two each before the merge. For a degree-two contraction with distinct neighbors, the two neighbors have odd residual degrees adding to four, hence 1 and 3. This is precisely the twice-subdivided edge. Equal neighbors leave either the pendant or the disconnected edge. Loops and lower-degree terminal graphs cannot supply new terms.

## Weights and signs

For an undirected loop-free multigraph G, orient its individual edge copies by any reference. Write d_v=deg(v)/2, m_ab for its edge multiplicities, and Z for the sum of (−1)^(number of reversed copies) over all balanced orientations of those copies. The coefficient of its reference-oriented homomorphism sum in C_k is

    Z · ∏_v [ (−1)^(d_v−1) d_v! (d_v−1)! ]
      / ( |Aut(G)| · ∏_(a<b) m_ab! ).

Indeed the labeled partitions provide k!/∏d_v! slot divisions; the partition Möbius function supplies the signed (d_v−1)!; each orientation with fixed directed multiplicities gives (∏d_v!)² source/target assignments divided by the directed parallel factorials. Distinguishing edge copies replaces those divisors by the ordinary parallel factorials and the signed count Z. Divide by k! and count unlabeled quotient shapes using |Aut(G)|. Changing the reference orientation negates the graph's sign and its coefficient together.

Use the cyclic reference of the octahedron, preserve surviving edge directions, orient any added pendant pair opposite ways and other added double edges identically.

| Lift | Automorphisms | Signed orientation count | Coefficient before reducing | Octahedron multiplier |
|---|---:|---:|---:|---:|
| Pair on edge | 4 | −16 | −1536 | 1 |
| Pair on nonedge | 16 | −4 | −288 | 1 |
| Split, opposing pairs kept | 8 | −18 | 144 | −1 |
| Split, opposing pairs mixed | 4 | 0 | 0 | −1 |
| Pendant double edge | 8 | 12 | −288 | −q |
| Disconnected double edge | 96 | 12 | 4 | −Nq |
| Edge subdivided twice | 4 | 6 | 96 | −q |

Summing gives −1968+192q−4Nq=−4(N²−49N+540). The disconnected term also equals C₂ times the degree-12 coefficient's octahedral term, providing a bookkeeping check.

## Finite checks

At N=20 the [exact coefficient difference](DOUBLY-REGULAR-19-PERMANENT-JET.md) has ΔC₁₂=2949120 and ΔC₁₄=58982400, with ratio 20. At N=24 use the first two rows of [McKay’s order-23 doubly regular tournament catalogue](https://users.cecs.anu.edu.au/~bdm/data/drtourn23.txt) and the skew completion described in that jet note. The octahedron counts are −1482624 and −229248. Independently, Gray-code enumeration of the half sign cube in the polynomial Glynn identity gives (C₁₂,C₁₄) ≡ (0,5) and (5,1) modulo 7. To replay the latter use

    per(tI+K) = 2^(1−N) Σ_(x∈{±1}^N, x_N=1) ∏_i (t+x_i(Kx)_i).

Its coefficients at t^(N−12) and t^(N−14) give the stated residues; only the histogram of the seven linear-factor residues is needed for each sign vector. These differences are (5,3) mod 7, as predicted by 8ΔO and 240ΔO.

The nine small graph entries can be replayed with this independent local orientation and automorphism enumerator:

```js
const O=[];
for(let g=0;g<3;g++)for(let a=0;a<2;a++)for(let b=0;b<2;b++)O.push([2*g+a,2*((g+1)%3)+b]);
const split=S=>[...O.map(([a,b])=>a===0&&S.includes(b)?[6,b]:b===0&&S.includes(a)?[a,6]:[a,b]),[0,6],[0,6]];
const complement=cycles=>{
  const no=new Set();
  for(const c of cycles)for(let i=0;i<c.length;i++){
    const a=c[i],b=c[(i+1)%c.length];no.add(Math.min(a,b)*7+Math.max(a,b));
  }
  const e=[];for(let a=0;a<7;a++)for(let b=a+1;b<7;b++)if(!no.has(a*7+b))e.push([a,b]);return e;
};
const cases=[
  [...O,[0,2],[0,2]], [...O,[0,1],[0,1]], split([2,3]), split([2,4]),
  [...O,[0,6],[6,0]], [...O,[6,7],[7,6]],
  [...O.filter(([a,b])=>a!==0||b!==2),[0,6],[6,7],[7,2]],
  complement([[0,1,2,3,4,5,6]]),complement([[0,1,2],[3,4,5,6]])
];
function check(e){
  const n=1+Math.max(...e.flat()),deg=new Int8Array(n), A=Array.from({length:n},()=>new Int8Array(n));
  for(const [a,b] of e){A[a][b]++;A[b][a]++;deg[a]++;deg[b]++;}
  let aut=0;
  function go(p){const i=p.length;if(i===n){aut++;return;}for(let j=0;j<n;j++)
    if(!p.includes(j)&&deg[i]===deg[j]&&p.every((v,k)=>A[i][k]===A[j][v]))go([...p,j]);}
  go([]);
  let plus=0,minus=0;
  for(let m=0;m<1<<e.length;m++){
    const d=new Int8Array(n);let sign=1;
    for(let i=0;i<e.length;i++){const [a,b]=e[i],s=(m>>i&1)?-1:1;d[a]+=s;d[b]-=s;sign*=s;}
    if(d.every(x=>x===0)){if(sign===1)plus++;else minus++;}
  }
  return [aut,plus-minus,plus+minus];
}
console.log(cases.map(check));
// [4,-16,120], [16,-4,116], [8,-18,62], [4,0,64], [8,12,76],
// [96,12,76], [4,6,38], [14,0,60], [48,0,60]
```

The [seminar’s distinction between information already in a pairing and information supplied by an extra query](https://app.slack.com/archives/C0CR5PHT4LR/p1796898291738759) motivated checking whether the next even degree actually distinguishes any additional boards.
