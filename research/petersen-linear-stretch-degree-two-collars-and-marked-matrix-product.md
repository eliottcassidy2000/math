# The Petersen 4/3 is a rank-two junction charge, not a per-round multiplier

For the [alternating-port recursive register](https://github.com/eliottcassidy2000/math/blob/c94ee0d9e106e6f3da72c87dd993953536fcdcca/research/golden-geodesic-recursive-petersen-register-minimum-lifts.md), the pointwise minimum at depth r is 3^r times the weight of the original bridge word. The [unrestricted Petersen result](https://github.com/eliottcassidy2000/math/blob/03db1e13c989ecfd7bdc1d08cce2ff34affd6b63/research/golden-geodesic-petersen-linear-stretch-all-depths.md) finds optimal worst stretch 4/3 at every depth. Two extensions identify the structure behind it:

1. A perfect matching and an orientation of its complementary cycles give an exact charge-balance identity, not merely an inequality.
2. Replace each Petersen edge by a path of **L edges** (a uniform degree-two collar). At **every** refinement depth r≥1, the optimum over **all** linear sections is exactly **1+1/(3L)**. Thus an eleven-edge collar gives 34/33, and an uncollared Petersen gives 4/3.

A degree-two circle has an exact linear lift and no such surcharge. The claims refer to this digital ring expansion, not physical edge lengths, the separate 300/601 spherical calculation, or the degree-57 Moore existence question.

## The charge list is a balanced half-edge labeling

For a cubic graph with a perfect matching M, give its two half-edges on every matching edge mark 0. Orient the cycles of the complementary 2-factor. Mark the outgoing half-edge of each oriented edge −1 and its incoming half-edge +1. Thus every vertex has one of each mark, and the two half-edge marks on an edge add to zero. This also applies after suppressing degree-two paths to a cubic graph: marks on the named ends of such a path are unchanged.

The three nonzero even binary patterns at a cubic vertex each have one absent port. Charge a pattern in the first round (use its long ring arc) when the absent port has mark −1, and charge it at all later rounds along its unique live rank-two port when the absent port has mark 0. Let C₀(x),C₁(x) be the two counts on the original partial patterns. Let m(x) be the number of *active cubic* vertices, not the number of active degree-two collar vertices. Then

    2C₀(x)+C₁(x)=m(x).

Indeed the excess over 1 for each active cubic vertex is the sum of the two selected half-edge marks: it is minus the absent mark. On an even word, every used collar path is used in its entirety, so the half-edge marks cancel in pairs. This is a signed **integral** balance. An orientation bit alone or an unsigned sum does not represent the relation.

Only the one live rank-two child port can face the same long/short decision again. At rank-one descendants and degree-two vertices choose the shortest arc on the only live nonzero pattern and extend linearly. This is why a long arc adds two edges, not a fresh proportional loss on the whole refined graph. Summing the charges gives the exact depth-r weight

    3^r |x| + 2·3^(r−1)C₀ + (3^(r−1)−1)C₁
      = 3^r |x| + 3^(r−1)m(x) − C₁(x).

For an original Petersen word of m active vertices with an L-edge collar on every original edge, |x|=Lm. Thus the ratio on each nonzero word is **1+1/(3L)−C₁/(3^r Lm)**. In particular it can approach the same constant from below as the depth grows; the worst cost does not compound. A pure circle has m=0, its sole live bit is rank one, and the ratio is exactly one. The older [degree-two cycle cover vs. genuine cubic Moore register](https://github.com/eliottcassidy2000/math/blob/03db1e13c989ecfd7bdc1d08cce2ff34affd6b63/research/golay89-prime-rails-paley-pants-and-ordinal-switches.md) is relevant at this level of carrier, not as an identification of the graphs.

## Exact lower bound even for a nonlocal linear lift

The old cycle space of the collared graph identifies with the original Petersen cycle space by broadcasting each edge bit onto its full path. At one original cubic vertex, the kernel of its three incident bridge readings is still spanned by the old pentagons avoiding that vertex. This is the same four-dimensional rank certificate as in the [unrestricted proof](https://github.com/eliottcassidy2000/math/blob/03db1e13c989ecfd7bdc1d08cce2ff34affd6b63/research/golden-geodesic-unrestricted-linear-distortion-every-depth.md). If a linear section lights the empty ring nonlocally, one of those pentagons does it. Its fine weight is at least 15L+6, giving ratio **1+2/(5L)>1+1/(3L)**. Thus any better section must factor locally on each original cubic vertex. A degree-two ring can only add more than its pointwise minimum, not compensate a long cubic lift. The published one-round minimax of C₀/m=1/2 for the named Petersen patterns now gives the lower bound 1+1/(3L). Projecting a deeper section to the first stage and applying the pointwise 3^(r−1) lower bound propagates the obstruction unchanged.

The replay also explains the 24 first-round optimal local charge lists. Petersen has six perfect matchings; each leaves two pentagons, with four orientations total. The resulting 24 charge lists are distinct, balanced as above, and exhaust the earlier minimizers. There are **five** first-round tight words for each list. At every original vertex these five words collectively use exactly the two nonzero local patterns other than the matching-zero charge. A stagewise-local schedule keeping optimal stretch cannot charge any tight word at any later depth: the first-round penalty already spends its whole normalized allowance. Thus its later charge at the live port is forced to be the matching-zero pattern at every stage. This does not classify arbitrary nonlocal sections at later stages.

## What transfers to matrix multiplication and what does not

On the named even patterns at a cubic vertex choose two binary coordinates (u,v). Every long-arc indicator is one of uv, u+uv, v+uv over F₂. All three have the **same** polarization

    q(x+y)+q(x)+q(y) = xᵀ J y,       J=[[0,1],[1,0]].

A degree-two collar or a cold descendant restricts this pairing to a one-dimensional input image, where its self-polarization vanishes. The live port has an invertible two-coordinate transport and hence preserves J. For a bank of marked columns U and V, all cross-terms form the actual matrix product Uᵀ J V. If the two shores are relabeled by A and B before gluing, the product becomes Uᵀ Aᵀ J B V. It agrees for *every* possible bank if and only if AᵀJB=J. For invertible binary 2×2 transformations this means **the same basis change on both sides**. Keeping two unnamed rank-two charts is therefore not equivalent to keeping the named connecting port. A one-sided rank-one collapse can retain a rank-one part of this product but cannot recover the missing outer-product leg for arbitrary banks.

This is a literal tournament–matrix dictionary: if row and column flags are put on different marked shores, their cross-arcs realize any binary matrix, while their internal orientations can stay fixed. Two such tables can contract only through the *same* middle shore. In the [two-tiling arithmetic dictionary](https://github.com/eliottcassidy2000/math/commit/4ee030eb6cb0c4242770bc7bd41e41b7153c11f1), straight and reflected seam placements give AB and AJB for its own marked permutation J; here the 2×2 swap J is the polar kernel, not an arbitrary reflection of a full tournament. The [8×8 tiling atlas](https://github.com/eliottcassidy2000/math/blob/03db1e13c989ecfd7bdc1d08cce2ff34affd6b63/research/sudoku-tournament-64-column-cube-and-eight-by-eight-defect-ranks.md) gives a complementary warning: matching 64 names does not make the edit graphs or all multiplications match. The [cyclic-triple refinement defect](https://github.com/eliottcassidy2000/math/blob/f7ea9c0400489ce360c47d4afac7f6d2b46f4f1d/research/golden-geodesic-symmetric-cycle-reverse-and-tournament-triple-defect.md) is another instance in which the shared index must be contracted before projection.

Two other archive uses are [the mixed-collar continuation register](https://github.com/eliottcassidy2000/math/blob/0e2f151f8820f4027de54d3046d38041213e48f4/research/gilbreath-mixed-collar-minimal-continuation-state.md), where a cheap present read need not preserve the state a later continuation uses, and [the October guarded tensor session](https://github.com/eliottcassidy2000/math/blob/03db1e13c989ecfd7bdc1d08cce2ff34affd6b63/05-knowledge/results/collatz_operator_tensor_bridges_20261007.md), where a finite gap ratio stops composing when the named valuation word changes. The present result is sharper in its model because the live coordinate is explicitly propagated and the signed charges balance. The **4/3 is a normalized write stretch**, not a matrix-multiplication exponent, an arithmetic speedup, or a proveable Moore-57 cutoff.

## Replay

```js
const V=[];for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)V.push((1<<a)|(1<<b));
const E=[],I=V.map(()=>[]);
for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)if(!(V[i]&V[j])){I[i].push(E.length);I[j].push(E.length);E.push([i,j]);}
const wt=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const C=(h,t)=>t.reduce((s,a,i)=>s+ +(h[i]===a),0);
const B=[],M=[];
for(let x=1;x<1<<15;x++){
 const t=I.map(J=>J.reduce((s,e,i)=>s+(x>>e&1)*(1<<i),0));
 if(t.every(z=>!(wt(z)%2)))B.push({x,n:wt(x),t:t.map(a=>a?Math.log2(7^a):-1)});
 if(t.every(z=>wt(z)===1))M.push(x);
}
const F=new Map;
for(const m of M){
 const h1=I.map(J=>J.findIndex(e=>m>>e&1)),done=new Set,cycles=[];
 for(let i=0;i<10;i++)if(!done.has(i)){
  let u=i,old=-1;const P=[];
  do{
   done.add(u);const [e,v]=I[u].filter(e=>!(m>>e&1)).map(e=>[e,E[e][0]^E[e][1]^u]).find(([,v])=>v!==old);
   P.push([u,e,v]);old=u;u=v;
  }while(u!==i);
  if(P.length!==5)throw Error("factor");
  cycles.push(P);
 }
 for(let b=0;b<1<<cycles.length;b++){
  const h0=[];
  cycles.forEach((P,j)=>P.forEach(([u,e,v])=>{const a=b>>j&1?v:u;h0[a]=I[a].indexOf(e);}));
  for(const {n,t} of B)if(2*C(h0,t)+C(h1,t)!==n)throw Error("balance");
  const critical=B.filter(({n,t})=>2*C(h0,t)===n);
  if(critical.length!==5||h1.some((a,i)=>JSON.stringify([...new Set(critical.map(({t})=>t[i]).filter(v=>v>=0))].sort())!==JSON.stringify([0,1,2].filter(v=>v!==a))))throw Error("forced tail");
  F.set(h0.join(""),h1.join(""));
 }
}
if(M.length!==6||F.size!==24)throw Error("count");
let eligible=0;
for(let d=0;d<3**10;d++){
 let i=d;const h=I.map(()=>{const j=i%3;i=(i-j)/3;return j;});
 const okay=B.every(({n,t})=>2*C(h,t)<=n);
 if(okay&&!F.has(h.join("")))throw Error("new optimum");
 if(okay)eligible++;
}
if(eligible!==24)throw Error("minimax");
const matrices=[];
for(let n=0;n<16;n++){
 const [a,b,c,d]=[0,1,2,3].map(i=>n>>i&1);
 if((a&d)^(b&c))matrices.push([a,b,c,d]);
}
const J=(x,y)=>((x>>1)&(y&1))^((x&1)&(y>>1));
const act=([a,b,c,d],v)=>(a*(v>>1)^b*(v&1))*2+(c*(v>>1)^d*(v&1));
for(const A of matrices)for(const B of matrices){
 const same=[0,1,2,3].every(x=>[0,1,2,3].every(y=>J(act(A,x),act(B,y))===J(x,y)));
 if(same!==(String(A)===String(B)))throw Error("collar gauge");
}
```
