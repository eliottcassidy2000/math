# Erdős #600: positive four-vertex corrections at every intermediate blowup size

Write F_b(n) for the maximum edges on n vertices when every edge lies in 1 through b triangles. This strengthens the [uniform-subset partial blowup](https://github.com/eliottcassidy2000/math/blob/304f844d5a14aa5c730690939f9a075d89802a53/research/erdos600_long_gap_windows_and_partial_blowup_envelope_20261214.md) of Nemenyi. In the first gap, the correction is **positive**, not merely a smaller rounding loss. It bears on [Erdős #600(i)](https://conjectures.io/problems/erdos600-erdos-600-parts-i), but does not settle eventual divergence.

For integers m≤n≤2m, put t=n/m, δ=min(t−1,2−t), and a(m)=F_1(m)/m². Then
```
F_2(n) ≥ t² F_1(m) + δ² · (F_1(m)−3)/(6(m−1)) − 1/3    (m≥3).
```
The right side may be rounded up to an integer. In particular, at any sequence of orders n with a bounded first gap, for **every** m with 1+η≤n/m≤2−η, where 0<η<1/2 is fixed,
```
a(n) > a(m) + c_η a(m)/n
```
uniformly for sufficiently large n along that sequence. In contrast to the random-subset bound, a flat normalized profile over those parents cannot realize a bounded gap. If a(n)≤a(m) for even one such m, then the first gap is Ω_η(F_1(m)/m)=n^(1−o(1)), using the usual Ruzsa–Szemerédi construction as recalled in [Erdős's original discussion](https://www.renyi.hu/~p_erdos/1987-28.pdf). The unproved case is a sequence of actual cap-one extremizers with the required local uphill density.

## A local correction that retains all triangle witnesses

Let G be an m-vertex cap-one graph with e edges. Give vertex i a weight x_i between 1 and 2, with sum n. The fractional edge score is Q(x)=Σ_{ij∈E(G)}x_ix_j. For integral weights it is realized by replacing each vertex by independent twins with the indicated multiplicity; each edge has exactly the multiplicity of its original unique witness vertex as its new page count. No old vertex or witness is removed.

A good block is four vertices supporting two disjoint named edges ab and cd with at most one edge between the two pairs. Equivalently their induced graph is 2K₂ or P₄. On this block add +εδ to the first two weights and −εδ to the last two, with ε an independent fair sign. Start all weights at t. These changes leave the total exactly n, preserve bounds, and have zero mean at each vertex. Within a block, the two named edges contribute +2δ² in expectation and the possible cross edge contributes −δ². Cross-block terms have zero mean correction by independence, and terms against untouched coordinates do too. Thus for L disjoint blocks there is a feasible fractional vector with Q(x)≥t²e+Lδ². The signs can also be picked by conditional expectation.

## Packing from surviving triangles, not from nonedge supply

Greedily remove disjoint good blocks until none remains. If the remaining induced graph contains a triangle abc, every vertex outside that triangle hits it at most once: a second contact would make a second page on a triangle edge. If it also contained an edge uv disjoint from abc, absence of a good block requires at least two cross edges from {u,v} to each of {a,b}, {b,c}, {c,a}. Summing requires at least six contacts counted with multiplicity, yet the two outside vertices give at most four. Thus no edge is disjoint from abc. A second triangle sharing at most one vertex would supply such an edge, and sharing two would violate cap one. The remainder has at most one triangle (but may have bare edges).

Initially G has exactly e/3 triangles. Each vertex lies in at most (m−1)/2 triangles, since the two incident edges used by different triangles are distinct. Hence 4L removed vertices destroy at most 2(m−1)L triangles, and L≥(e−3)/(6(m−1)). This uses a different kind of matching than [the high-codegree tensor obstruction](https://github.com/eliottcassidy2000/math/blob/31c003e138f985af91507df6c05efdf228c4cb6c/research/erdos600_schlafli_tensor_matching_edit_obstruction_20261214.md): the two marked edges already exist and we insert no new quotient edges. The obstruction to fixed-order clone/delete does not apply either.

## Round without giving back the gain

While two fractional coordinates are nonadjacent in G, move along their opposite-sign exchange to a box endpoint that does not lower Q. This is possible because with all other coordinates fixed Q is affine along that line. Each move reduces the fractional count, so eventually the remaining fractional coordinates form a clique of size k≤3. Write those weights as 1+f_i, with f_i∈(0,1) and integer sum S. The slice 0≤f_i≤1, Σ f_i=S has only 0–1 vertices, so choose a random endpoint with marginals f_i and exactly S ones (a finite convex combination suffices). Linear terms retain their expectations. The score on the clique loses exactly Σ f_i(1−f_i)/2, at most 1/3: for k=3 use S=1 or 2 and Cauchy–Schwarz; k=2 costs at most 1/4. Some rounded vector achieves this expected score. For general cap b the same nonedge pivot leaves a clique of size at most b+2, so even without any positive blocks F_(2b)(n)≥t²F_b(m)−(b+2)/8, an additive constant rather than same-order-sized random rounding loss.

For the stated uphill corollary, if g(n)=F_2(n)−F_1(n)≤B then n²(a(n)−a(m))≥η²(F_1(m)−3)/(6(m−1))−B−1/3. Since F_1(m)/m→∞, this is uniformly at least η²F_1(m)/(12m) for large m; m≥n/2 gives the claim, for example with c_η=η²/24. No monotonicity of a(n) has been assumed.

## Archive decisions

- [August's weighted relation-role probe](https://github.com/eliottcassidy2000/math/blob/cb7d7113a75fafe2ff9a79bd165daf46f4bc5864/04-computation/lrc_relation_role_chart_weighted_closure_probe_20260815.py) separates exact coboundaries from physical endpoint currents. Here total weight is conserved under a signed exchange, but that alone would not preserve pages if weights reached zero. The positive lower box wall is the witness mark.
- [October's graceful square exchange](https://github.com/eliottcassidy2000/math/blob/cb7d7113a75fafe2ff9a79bd165daf46f4bc5864/05-knowledge/results/graceful_square_exchange_20261019.md) distinguishes convex-looking order moves from legal local exchanges. Here the induced four-vertex marking supplies the favorable quadratic sign; unrestricted disjoint edges do not have it.
- [November's Eisenstein–Bernstein tensor argument](https://github.com/eliottcassidy2000/math/blob/cb7d7113a75fafe2ff9a79bd165daf46f4bc5864/05-knowledge/results/session139_incidence_moduli_and_stability_20261102/stability/EISENSTEIN_BERNSTEIN_TENSOR_PROOF.md) cancels mixed terms by independent choices while retaining a named contribution. The transfer here is independent signs to isolate within-block score, not its mod-2 norm bound.
- The [change-of-size atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-size-change/README.md) prompted retaining the positive fiber at each vertex, not just total size. This is separate from the recent two-parameter LP rounding in a fixed named-center chart.

## Exact replay

154 labeled cap-one graphs (including edgeless) on 3 through 6 vertices; 1,036 graph/order pairs. The checker exhausts all integral blowup assignments to validate the packing and the normalized edge lower bound, not the full conjecture.

```js
function check() {
 let graphs=0, cases=0;
 for(let m=3;m<=6;m++){
  const E=[];for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)E.push([i,j]);
  for(let mask=0;mask<2**E.length;mask++){
   const ed=E.filter((_,j)=>mask>>j&1), A=Array.from({length:m},()=>Array(m).fill(0));
   for(const [i,j] of ed)A[i][j]=A[j][i]=1;
   if(ed.some(([i,j])=>A[i].reduce((s,v,k)=>s+v*A[j][k],0)!==1))continue;
   graphs++;
   let rem=(1<<m)-1,L=0;
   for(;;){
    let found=false;
    for(const [a,b] of ed){
     for(const [c,d] of ed){
      const bits=(1<<a)|(1<<b)|(1<<c)|(1<<d);
      if(a===c||a===d||b===c||b===d||(bits&rem)!==bits)continue;
      if(A[a][c]+A[a][d]+A[b][c]+A[b][d]>1)continue;
      rem^=bits;L++;found=true;break;
     }
     if(found)break;
    }
    if(!found)break;
   }
   if(6*(m-1)*L<ed.length-3)throw Error('packing');
   const best=Array(m+1).fill(-1);
   for(let s=0;s<1<<m;s++){
    const w=Array.from({length:m},(_,i)=>1+(s>>i&1));
    const k=w.reduce((t,x)=>t+x,0)-m;
    best[k]=Math.max(best[k],ed.reduce((t,[i,j])=>t+w[i]*w[j],0));
   }
   for(let n=m;n<=2*m;n++){
    cases++; const d=Math.min(n-m,2*m-n);
    if(3*m*m*best[n-m]<3*n*n*ed.length+3*L*d*d-m*m)throw Error('bound');
   }
  }
 }
 return {graphs,cases};
}
console.log(check());
```
