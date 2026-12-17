# Nine quadratic collar channels remove the Petersen's 4/3 stretch at every depth

The [all-depth optimal linear stretch](https://github.com/eliottcassidy2000/math/blob/a6fc5ffa20070a183f808d0415a5d180eeb03f79/research/golden-geodesic-petersen-linear-stretch-all-depths.md) is a single factor 4/3 relative to the pointwise optimum 3^r|x|, not a factor paid independently at each round. Here is a different exact price: add one layer of binary ANDs of linear forms in the **original** cycle word, with linear pre- and postprocessing. **Nine AND channels are necessary and sufficient for exact shortest lifts at every positive depth.** This gives a literal matrix multiplication bridge, not a bound on the complexity of general matrix multiplication.

## Local nonlinearity and its conserved relation

At an original vertex v list its three bridges in a fixed order and write their pattern (a_v,b_v,a_v+b_v). The six ring edges come in three two-edge arcs; take the arc opposite the third port. The shortest rule puts a one there exactly in the pattern (1,1,0), so the two edges of this arc both read a_v b_v. The other arcs read a_v(a_v+b_v) and b_v(a_v+b_v); on binary inputs these equal a_v+a_v b_v and b_v+a_v b_v. Equivalently the three active inputs use three short arcs, and their XOR is the whole ring. The failure of linearity is one marked quadratic function per vertex, not a lost bridge count.

For input cycles x,y, the polarization of q_v=a_v b_v is
     
    B_v(x,y)=a_v(x)b_v(y)+b_v(x)a_v(y).
     
This equals the dot product of their three port bits at v; the a·a and b·b contributions cancel against those of the third bit. Summing over vertices counts each shared edge twice, so Σ_v B_v=0. Therefore Σ_v q_v is linear, even though each q_v is nonlinear. For Petersen these ten alternating forms have rank **nine** (the replay gives their exact rows on a six-cycle basis). The displayed all-vertex relation is the only dependence.

More generally the sum over a vertex subset S is the dot product of the two cycles restricted to the marked cut δ(S). It vanishes identically exactly when the projected cycle space on the cut is self-orthogonal. To compute that projection, contract every connected component of G[S] and G[not S]. The attainable cut patterns are exactly the cycle space of the resulting bipartite multigraph: the even conditions in each component are necessary, and any even list of boundary endpoints in a connected component can be paired and joined by paths. Thus this is a test on the *wired* cut, not the number of edges in the collar.

## Exact gate price and persistence

One AND of two linear binary forms contributes at most one alternating form to the span of the output polarizations. Hence even allowing all nine channels to use globally mixed linear inputs, a one-layer circuit needs at least nine. For sufficiency compute any nine q_v and obtain the tenth from their XOR plus the linear correction. In the binary square matrix chart this is the diagonal of a product of two marked diagonal matrices, with one slot redundant by incidence. The lower bound counts scalar bilinear channels in this specific computation, not gates in an unrestricted nonlinear circuit.

At any depth, collapse to the first expanded level. A shortest fine word must project to a shortest word at that level, since every further lift costs at least three times its projection's weight. That gives the same lower bound. For sufficiency, each descendant vertex in an original cluster sees only the named original two-bit pattern of that cluster: its boundary uses just original bridges and its internal state is obtained from the earlier local pattern. Every descendant edge with that ancestral label is therefore a binary function of just (a_v,b_v), zero at (0,0). Each such function is a linear combination of a_v,b_v,a_v b_v. The original bridges themselves remain linear. Thus the same nine quadratic channels, with different linear readouts, suffice for every depth and can even emit several depths at once.

## What actually transfers

- **Degree two versus degree three.** On the degree-two Moore pentagon each nonzero local port pattern is uniquely forced, so its shortest lift is linear at every depth and this quadratic budget is zero. Petersen has degree three and every two-dimensional port gives the active-pattern obstruction. This comparison does not extend by degree alone to a general cubic graph: the cut criterion controls the dependence between the local charges.
- **Matrix multiplication and two tilings.** The [marked arithmetic chart](https://github.com/eliottcassidy2000/math/blob/ab014b69067e413f5c763086cc79a491d05b814c/05-knowledge/results/ramanujan_two_tiling_matrix_product_intrinsic_tournament_frame_20261212.md) retains the diagonal and the common intermediate addresses. It can encode the diagonal product above; a strict off-diagonal pair without the seam labels cannot certify the omitted channel. The [March codec](https://github.com/eliottcassidy2000/math/commit/13d150f71366ba520f219679b2c5f34334455e2c) prompted this separation; use the later marked chart for the exact dimension count, not the arithmetic count in that historical commit.
- **Collars.** The [November reflected collar](https://github.com/eliottcassidy2000/math/blob/ea9e7ef4d665227943b6ca808839e3518db8c7c5/05-knowledge/results/chanpak_free_seam_second_move_20261117/collars/collar.py) retains signed right and left seam terms and contracts them at a join. Here the corresponding sidecar is the alternating form of the two named port directions. It cancels over both sides of the entire graph, yet it feeds the actual short-arc decisions locally. Neither the November collar's numerical parameters nor the Petersen's stretch transfer to arbitrary matrix products.

## Exact replay

```js
const out=(()=>{
const E=[],I=Array.from({length:10},()=>[]),V=[];
for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)V.push((1<<a)|(1<<b));
for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)if(!(V[i]&V[j])){I[i].push(E.length);I[j].push(E.length);E.push([i,j]);}
const M=[];const add=(x,A)=>{while(x){const k=31-Math.clz32(x);if(A[k])x^=A[k];else{A[k]=x;return true}}return false;};const basis=[];
for(let x=1;x<1<<15;x++)if(I.every(L=>L.reduce((s,e)=>s^(x>>e&1),0)===0)&&add(x,M))basis.push(x);
let Q=I.map(L=>{let z=0,k=0;for(let i=0;i<6;i++)for(let j=i+1;j<6;j++){const [a,b]=L;
z|=(((basis[i]>>a&1)&(basis[j]>>b&1))^((basis[j]>>a&1)&(basis[i]>>b&1)))<<k++;}return z});
let T=[];for(let q of Q)add(q,T);
function wt(x){let w=0;for(;x;x&=x-1)w++;return w}
let checks=0;for(let x=0;x<1<<6;x++){let z=0;for(let j=0;j<6;j++)if(x>>j&1)z^=basis[j];
let q=I.reduce((a,L)=>a^((z>>L[0]&1)&(z>>L[1]&1)),0);
let l=basis.reduce((a,b,i)=>a^((x>>i&1)&I.reduce((t,L)=>t^((b>>L[0]&1)&(b>>L[1]&1)),0)),0);
if(l!==q)throw Error(x);checks++;}
return {basis,Q,rank:T.filter(Boolean).length,xor:Q.reduce((a,b)=>a^b,0),checks};
})();
if(out.rank!==9||out.xor!==0||out.checks!==64)throw Error(JSON.stringify(out));
```
