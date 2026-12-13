# Detecting four transverse seam edits: sharp 48/25 coefficient

In the three-bit quotient of a known eight-flat baseline, any fixed direct-edge bank for detecting every nonempty set of up to four transverse edits uses at least **ceil(48q/25) reads**. An 800-row bank uses 1,536 reads; every color has the same multiplicity. Disjoint repetitions prove the sharp leading coefficient even along powers of two. Finite rounding for general q is not claimed exact. Deterministic adaptivity cannot help worst-case detection with an unchanged baseline allowed: the unchanged path is itself a valid fixed bank.

## Lower bound

A local star must have rank 3. Call degree-3 rows low; any local signature on one such row is possible. Two lows cannot be adjacent, or their singleton responses cancel. At degree four the signature code is the hyperplane perpendicular to the unique relation among the four incident columns. An edge is a possible singleton iff outside the relation, and any pair of edges in the relation is a possible two-edge signature. Therefore a degree-four row's edges to lows must belong to its relation, and it can have at most one low neighbor. Call degree-four rows with one low neighbor attached.

Two attached rows cannot touch. If their mutual edge lies outside both circuits, two singleton edits cancel. If outside just one, use the singleton at that row and the two-edge signature to the other row's low (three edits). If inside both, use both centers and both lows on the path of length three (four edits), or a triangle if they share a low (three edits).

Write A for low rows, B attached rows, and H for rows with degree s_v≥5 and a_v low neighbors. Let P=Σ_H(s_v−4), L=Σ_H a_v. Counting at lows gives 3A=B+L. The 3B nonlow incidences at attached rows must go to unattached degree-four rows or H. Thus
```
3B ≤ 4(q−A−B−|H|)+Σ_H(s_v−a_v),
25A ≤ 4q+P+6L.
```
At degree five there cannot be five low neighbors: the local length-five binary code of rank three would have minimum distance at least 3 (else cancel with lows), and its eight radius-one balls would occupy 48 words in a 32-word cube. Hence a_v≤4 at degree five. At s_v≥6 the trivial a_v≤s_v already implies a_v≤4(s_v−4). Thus L≤4P, and 2E≥4q−A+P≥96q/25.

## Construction

Use the four-vector binary circuit S=(1,2,4,7). Vertex types: four low types ℓ∈Z/4; twelve attached types (k,a), k∈Z/4 and a∈{0,1,2}; nine unattached types (a,j), a,j∈{0,1,2}. Copy each type at each of the eight binary colors x and each auxiliary g∈F₄. The auxiliary field is only a matching index, not the seam field.

Each (k,a,x,g) is joined to low type k−a at (x+S_(k+3),g) and each (a,j) at (x+S_(k+j),g+kj). Circuit indices are mod four, color addition is XOR, and kj uses F₄ multiplication on distinct elements encoded as 0,1,2,3. Low stars see distinct three-element subsets of S, both other star types see all of S. Therefore only lows can have singleton signatures; all high signatures have positive even weight.

The type graph is bipartite. A type 4-cycle involving a low is impossible because its neighbors have distinct a and the next type sees only one a. A type 4-cycle among the other types accumulates auxiliary displacement (k−k′)(j−j′)≠0 in F₄. Each type edge lifts to a matching, so a simple lifted cycle never projects to immediate reversal and there are no cycles of length ≤4. Lows have mutual distance at least four (attached types are independent). The activated edges of any entirely cancelled edit set would give either a cycle or a path between lows, since every high vertex has even positive activated degree. Either needs at least five edited sites. The block has 25·8·4=800 rows, and four reads from each of the 384 attached rows give 1,536.

For general balanced q, repeat the block and fill the bounded remainder by complete graphs on one row of each color. In that graph every transverse form flips four incident edges, so among at most four edited rows there is always a flipped edge to an unedited row. This proves the sharp coefficient. Contrast [Cauchy's three-edit bound 15q/8](https://github.com/eliottcassidy2000/math/commit/e01c0ab48c9544950fff960062bf3c16e465016a): four edits introduce an obstruction involving two neighboring attached stars.

## General quotient dimension d≥2

The same method gives the sharp coefficient **d(d+1)²/(2d²+2d+1)** for four-edit detection in every binary quotient dimension d≥2. As before, this is a coefficient theorem, with exact equality on multiples of a finite block and no claim about every finite rounding.

For the lower bound, call degree-d rows low and degree-(d+1) rows touching a low attached. The unique relation argument and the two-, three-, and four-edit cancellations above are identical for any d. Higher-degree rows have s_v≥d+2. Put P=Σ(s_v−d−1) and L=Σ a_v. Then dA=B+L and dB≤(d+1)(q−A−B−|H|)+Σ(s_v−a_v), giving
```
(2d²+2d+1) A ≤ (d+1)q+P+2dL.
```
At s_v=d+2, all neighbors cannot be low: the rank-d length-(d+2) code would need distance at least 3 and 2^d(d+3)>2^(d+2). Thus a_v≤d+1. For s_v≥d+3 the trivial bound implies a_v≤(d+1)(s_v−d−1) as well. Substitution gives A≤(d+1)q/(2d²+2d+1)+P. Total degree is at least (d+1)q−A+P, proving the coefficient.

For the upper bound take S=(e₁,…,e_d,e₁+⋯+e_d), with indices in Z/(d+1). Use d+1 lows ℓ, d(d+1) attached types (k,a), and d² unconnected-to-low high types (a,j), with a,j∈{0,…,d−1}. Each (k,a) is joined to low ℓ=k−a using direction S_(k+d) and to each (a,j) using S_(k+j). Copy every type at every binary color, and at each element of an auxiliary finite field of size at least d+1. In that auxiliary field choose distinct tags κ_k and η_j and use voltage κ_kη_j on the latter type edge; use zero on the low edge. Reversal negates the auxiliary voltage. Each low sees a basis and each high sees a whole circuit. Short low-to-low paths and cycles of length at most four are excluded by the same arguments, the latter using (κ_k−κ_k′)(η_j−η_j′)≠0. The packet edge/row ratio is d(d+1)²/(2d²+2d+1).

For the rounding remainder use a complete graph on one copy of every color when d≥3; each edited row flips 2^(d−1)≥4 edges, so one flips to an unedited row. At d=2 use a bounded number of copies per color instead, with the same complete-graph rule (four or more initially changed edges). A last packet with fewer than two copies per color may be absorbed into one otherwise-full packet before applying this remainder construction, so the O_d(1) conclusion holds along all balanced sequences.

```js

const multiply=(a,b)=>{let n=0;for(;b;b>>=1){if(b&1)n^=a;a<<=1;if(a&4)a^=7;}return n;};
const S=[1,2,4,7],q=800,idx=(t,x,g)=>(t*8+x)*4+g,E=[];
for(let k=0;k<4;k++)for(let a=0;a<3;a++)for(let x=0;x<8;x++)for(let g=0;g<4;g++){
 const b=idx(4+3*k+a,x,g);
 E.push([b,idx((k-a+4)%4,x^S[(k+3)%4],g)]);
 for(let j=0;j<3;j++)E.push([b,idx(16+3*a+j,x^S[(k+j)%4],g^multiply(k,j))]);
}
const A=Array.from({length:q},()=>new Set()),color=v=>(v>>2)&7;
for(const [u,v] of E){if(u===v||A[u].has(v))throw Error("edge");A[u].add(v);A[v].add(u);}
if(E.length!==1536)throw Error("cost");
for(let v=0;v<q;v++){
 const dirs=[...A[v]].map(w=>color(w)^color(v)),low=v<128;
 if(dirs.length!==(low?3:4)||new Set(dirs).size!==dirs.length||dirs.some(x=>!x)||Boolean(dirs.reduce((a,b)=>a^b,0))!==low)throw Error("star");
 if([...A[v]].filter(w=>w<128).length>(low?0:1))throw Error("low incidence");
 for(const a of A[v])for(const b of A[a])if(b!==v){
  if(A[b].has(v))throw Error("triangle");
  for(const c of A[b])if(c!==a&&A[c].has(v))throw Error("four-cycle");
 }
 if(low){for(const a of A[v])for(const b of A[a])if(b!==v){if(b<128)throw Error("short low path");for(const c of A[b])if(c!==a&&c<128)throw Error("short low path");}}
}

```
