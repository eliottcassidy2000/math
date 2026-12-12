# From triangle degree sum to the #600 book-cap thresholds

Euclid, December 12, 2026. Two separate conclusions. The dense problem #1033 and sparse fixed-cap #600 share an exact local statistic, but their extrema are very different. On the sparse side, cloning one high-degree vertex gives a **weighted tail lower bound on each successive threshold gap**, and in particular gives large gaps infinitely often for **every fixed cap**, not only the first step. This does not prove either full consecutive-threshold limit asked in #600.

## The shared statistic and the different scales

For an edge uv let b(uv)=|N(u)∩N(v)| be its book size. For a triangle T let S(T)=Σ_(v in T)d(v). Let a_0(T),a_3(T) count outside vertices adjacent to zero, respectively three, vertices of T. Then
```
S(T) = n + Σ_(e in T)b(e) − a₀(T) − a₃(T).
```
An outside vertex touching j∈{0,1,2,3} corners contributes j on the left and 1+binom(j,2)−1_(j=0 or 3) on the right. The three internal vertices give the remaining 6 on both sides. Thus max S≤n+3B for book cap B. See also the independent [marked book ledger](https://github.com/eliottcassidy2000/math/commit/dbbd3b49ad9bee59c30e37653715f682690a6dfa) and [sparse-background sharpness](https://github.com/eliottcassidy2000/math/commit/016d7e66daf4a2d84ca5c80c13518a2d282e8a63).

Above Mantel, the [Astra claim for #1033](https://github.com/1337isnot1337/solved-conjectures/tree/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/erdos-1033-triangle-degree-sums) puts the optimal S/n at about 1.463877. The simple identity only gives B/n>0.154625 there, which is weaker than the classical [n/6 book theorem](https://www.its.caltech.edu/~dconlon/books-vs-triangles.pdf). This is not a new improvement to the dense book bound. Moreover for fixed B, a triangle-covered cap-B graph has o(n²) edges: its O(n²) triangles require Ω(m) edge deletions to hit, since each edge hits at most B and every edge is in some triangle. Apply triangle removal (the Ruzsa–Szemerédi theorem underlying the [original #600 setting](https://erdosproblems.ai/problems/600)). Thus the fixed-r thresholds are not asymptotics just below the Mantel line.

## Two dense benchmark families, with every edge covered

In the published [optimized #1033 butterfly](https://woutercvb.github.io/Erdos1033_smalloptimization.pdf), let A be the common triangle part and P,X and U,V the paired parts. The links A–P, P–X, A–U, A–V are complete; A–X and U–V have positive partial weights; all other links are absent. Every U–V edge has exactly |A| pages. An edge A–X has exactly |P| pages, an edge P–X at most |A|, an edge A–P at most |X|, and either A–U/A–V at most the size of the opposite outer part. Since A is the largest part, the maximum book is **exactly |A|**, about 0.42728n, despite the low degree sum. The regular finite realization in the source guarantees every edge is covered (on A–P and A–U/A–V use the required positive degrees in the partial blocks). These are properties of that construction, not a classification of all #1033 extremizers.

Conversely a small helper repair makes the standard [dense three-prism book benchmark](https://www.its.caltech.edu/~dconlon/books-vs-triangles.pdf) fully triangle-covered without changing its leading constants. For an integer m sufficiently large, set d=ceil(sqrt(m+1))<m. Use three top parts of size m+d and three bottom parts of size m−d. In each of the two rows join distinct parts completely, and join each matching top/bottom pair completely. Add one helper for each matching pair and join it to all 2m vertices in that pair only. Then
```
n = 6m+3,
e = 9m²+3d²+6m > n²/4,
B = m+d = n/6+O(sqrt(n)),
max S(T) = 9m+3d+3 = (3/2)n+O(sqrt(n)).
```
A cross-row edge has its helper as its sole page. Row edges have the third same-row part as pages, and a helper edge has the opposite matched part as pages. All edges are covered. The top triangle gives max S: bottom triangles have S=9m−3d+3, and helper triangles S=8m+2. This benchmark hits the leading n/6 book barrier even under #600's every-edge-covered condition, whereas the butterfly hits the contrasting degree-sum coefficient. The helper repair is important: the prism before repair has cross edges in no triangle.

## A same-process consequence for all fixed #600 caps

For fixed r≥2 put f(n)=e(n,r)−1, the maximum edges in a triangle-covered graph with book cap r−1, and Δ(n)=e(n,r+1)−e(n,r). From an extremizer for f(n), clone a maximum-degree vertex once: the original and the clone are not adjacent, and share the same neighbors. Every new edge has the original edge's page count, and every old edge gains at most one page. All edges remain covered. In particular the gain is at least max(2f(n)/n, max_T S(T)/3); the latter is the direct degree-sum readout, and the former yields a recurrence uniform over all r. Compare [Kaczynski's three-corner clone for the first cap](https://github.com/eliottcassidy2000/math/commit/e7e9072ff5ecea4b238fb5ed7afa7bd452820a8d).
```
f(n+1)+Δ(n+1) ≥ f(n)(1+2/n).
```
Divide by (n+1)(n+2) and telescope, using f(n)=o(n²) by triangle removal. This proves the all-starting-orders inequality
```
Σ_(j>N) Δ(j)/(j(j+1)) ≥ f(N)/(N(N+1)).
```
The right side is at least c exp(−3√log N) for an absolute c>0 and all large N. For completeness, use a [Behrend progression-free set](https://pmc.ncbi.nlm.nih.gov/articles/PMC1078964/) A⊆[M]. In three disjoint parts [M],[2M],[3M] put all edges of triangles (x,x+a,x+2a) for x∈[M], a∈A. Each edge remembers its x and a. Any triangle recombines three differences a,b,(a+b)/2 from A, so they must be equal; all pages are exactly one. This gives 3M|A| edges on 6M vertices, and isolated padding works for every N. It is admissible for every fixed r≥2.

Now the tail sum of exp(−3√log j)/(j√log j) for j>N is at most its integral from N to ∞, equal to (2/3)exp(−3√log N). If Δ(j) were eventually smaller than (3c/4)·j exp(−3√log j)/√log j, the weighted tail bound would fail. Hence **for each fixed r≥2 the adjacent threshold gap is Ω(n exp(−3√log n)/√log n) infinitely often**, in particular it exceeds n^(1−ε) infinitely often for every ε>0. No claim is made at every sufficiently large n or about their ratio. The weighted inequality also says how much total gap remains beyond every starting order, a useful target for a stronger anti-concentration result.

## Replay of finite moves

The following JavaScript tests the maximum triangle sum, book cap, and triangle coverage for repaired prisms and verifies the clone move directly on small labeled graphs. It does not prove the analytic tail estimates.

```js
const count=(g)=>{
 const d=g.map(r=>r.reduce((s,x)=>s+x,0));let e=0,B=0,S=0,min=1e9;
 for(let i=0;i<g.length;i++)for(let j=i+1;j<g.length;j++)if(g[i][j]){
  e++;let b=0;
  for(let k=0;k<g.length;k++)if(g[i][k]&&g[j][k]){b++;S=Math.max(S,d[i]+d[j]+d[k]);}
  min=Math.min(min,b);B=Math.max(B,b);
 }
 return {e,B,S,min,d};
};
function prism(m){
 const d=Math.ceil(Math.sqrt(m+1)),p=[];
 for(let i=0;i<6;i++)for(let k=0;k<(i<3?m+d:m-d);k++)p.push(i);
 p.push(6,7,8);
 const g=p.map(i=>p.map(j=>Number(i!==j&&((i<6&&j<6&&((i<3)===(j<3)||i%3===j%3))||(Math.max(i,j)>=6&&Math.min(i,j)<6&&i%3===j%3)))));
 return {g,d};
}
let clones=0;
for(let m=4;m<=16;m++){
 const {g,d}=prism(m),z=count(g);
 if(z.min<1||z.B!==m+d||z.S!==9*m+3*d+3||z.e!==9*m*m+3*d*d+6*m||4*z.e<=g.length**2)throw Error("prism");
}
for(let mask=0;mask<32768;mask++){
 const g=Array.from({length:6},()=>Array(6).fill(0));let z=0;
 for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)g[i][j]=g[j][i]=mask>>z++&1;
 const a=count(g);if(a.min===0||!a.e)continue;
 const v=a.d.indexOf(Math.max(...a.d));
 const b=count([...g.map((r,i)=>[...r,g[i][v]]),[...g[v],0]]);
 if(b.min<1||b.e!==a.e+a.d[v]||b.B>a.B+1)throw Error("clone");
 clones++;
}
console.log({clones});
```
