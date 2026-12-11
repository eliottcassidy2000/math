# The local Moore decagon count is a centered OA response plus a two-path square sum

2026-12-11. Continue the [saturated Moore-57 near graph](https://github.com/eliottcassidy2000/math/commit/4ea61d5dbc97c6547cfeec5182ac4dcd3219365e), its [global decagon law](https://github.com/eliottcassidy2000/math/commit/614c06f00f4d413e66c7f0c1daf0ef7e8629bf2a), and Euler's edge-level formula in the proof thread. The expression below replaces summation over pentagons through an edge by single-edge matrix reads and two incident sums. All conclusions about Moore-57 are conditional on the saturated fifteen-copy configuration.

Let \(D,D_2,E\) be the near adjacency, distance-two and distance-three matrices. Let \(C\) count adjacent-symbol agreements in the 15 Hoffman–Singleton coordinates. Put \(C_2=C\circ D_2,\ C_3=C\circ E,\ M=C_3-2E\), using entrywise multiplication. For each edge \(uv\), define
\[
 U_{uv}=\sum_{w\sim v,\ w\ne u} C_{uw}^2+
              \sum_{w\sim u,\ w\ne v} C_{vw}^2 .
\]
The exact number of simple decagons through that edge is
\[
 \boxed{\ \#C_{10}(uv)=127571315220-U_{uv}
                      +(DMD-ME-EM)_{uv}.\ }
\]
In particular, the lower global endpoint \(M=0\) eliminates the entire nonlocal term, but need not force edge uniformity: the exact remaining read is \(U_{uv}\), whose mean is 600. At the other endpoint \(C_2\) takes only values 2 and 3 on distance-two pairs; then \(U_{uv}=408\) at every edge, so only the centered matrix term can vary.

## A pentagon calculation in any girth-five graph

In any graph of girth at least five, let \(W\) be a symmetric mark supported on distance-two pairs, and sum its five turn marks over every pentagon containing a fixed edge \(uv\). The resulting sum equals
\[
 \sum_{w\sim v,\ w\ne u}W_{uw}(D^3)_{uw}
 +\sum_{w\sim u,\ w\ne v}W_{vw}(D^3)_{vw}
 +(W D_2+D_2 W+D W D)_{uv}.
\]
The turns containing the edge are the first two sums: the three-edge closures of the indicated two-path are all simple pentagon closures. For the next two turns, orient the pentagon as \(u,v,a,b,c,u\); its middle vertex \(b\) is distance two from both endpoints. Conversely every such \(b\) fixes the two unique two-paths to \(u,v\) and thus the pentagon. The marks \(W_{vb}, W_{ub}\) are precisely \(W D_2,D_2 W\). The opposite turn is \(W_{ac}\): choosing \(a\sim v,c\sim u\) at distance two specifies the unique middle \(b\), giving \(D W D\). The mark being supported at distance two excludes the degenerate choices.

## Specialization and constants

Apply this to \(W=C_2\). For near distance two, \((D^3)_{uw}=26+C_{uw}\). Both adjacent row sums in the formula are 90 by \(DC=90J-6(E+15I)\). Consequently the first two terms are \(4680+U_{uv}\). Also on a near edge,
\[
 (CD_2)_{uv}=(D_2C)_{uv}=(DCD)_{uv}=3690.
\]
Indeed \(C\) is a polynomial in \(D\) and \(J\), \(D_2=D^2-42I\), and \((D^2C)_{uv}=90\cdot42-6\cdot15=3690\) since \((DE)_{uv}=0\).

For clarity, summing the 15 quotient equations gives \(DE=15J-E-15I-C-15D\): the coefficient on \(J\) here is **15**, not the 14 displayed in the earlier near/far note. Each quotient contributes its complement adjacency \(J-I-X\); the earlier expression for \(C\) as a polynomial, and its pentagon count, agree with 15. A check is that \((DE)_{uv}=0\) on a near edge, because a neighbor of one endpoint is distance at most two from the other.

It follows that the turn-mark sum is
\[
 15750+U_{uv}-(C_3D_2+D_2C_3+DC_3D)_{uv}.
\]
There are 210 choices of distinct ordered agreement columns across a near edge, each specifying a unique OA row, so \((E^2)_{uv}=210\); also \((DE)_{uv}=0\). Hence \((ED_2)_{uv}=735-210=525\), and \((DED)_{uv}=525\) by multiplying the corrected \(DE\) formula by \(D\). Insert \(C_3=2E+M\). The \(2E\) terms contribute 3,150. The rows of \(M\) sum to zero, and \(M,DM,MD\) are zero on a near edge by their support, so the remaining term on an edge is \(DMD-ME-EM\).

Euler's directed-edge nonbacktracking return is 127,832,064,776. Subtracting nonsimple walks leaves \(127571327820\) minus the turn-mark sum: each of the 1,156 pentagons through the directed edge costs 225,551 outside its variable turn marks. This constant comes from its doubled traversal and the overlap tally \(2V-3F+P_2\), with \(V=5(24276-1)\), \(F=5(1156-1)\), \(P_2=125+\sum C\), excluding the chosen pentagon from all counts. Combining yields the boxed formula.

As a consistency check let \(V_3=\sum_{\{u,v\}:\operatorname{dist}=3}(C_{uv}-2)^2\). The global mean of \(U\) is \(600-V_3/26250\), since each distance-two pair contributes its square to two edge reads. Comparing to the global decagon law gives
\[
   \operatorname{mean}_{uv\text{ edge}} (DMD-ME-EM)_{uv}=V_3/17500.
\]
Thus averaging the linear read in the marked matrix reproduces the quadratic variance because its coefficients depend on the near graph supporting those marks. It does not assert either endpoint of the variance budget is realizable.

## Three archive tests

1. [Finite-width Ferrers transport](https://github.com/eliottcassidy2000/math/commit/1e56ed40241f1a06518aa7908aaf) suggested eliminating a middle position instead of summing full paths. Girth makes the middle two-path unique and gives the three products above.
2. [Affine fixed-point criterion](https://github.com/eliottcassidy2000/math/commit/8d83026c634fb088d6526ab160fd9cfa4bb5c261) suggested centering away a constant component before applying the read. Centering here at \(2E\) separates the saturated OA mean from the deviation.
3. [Square-sum four-clique shape law](https://github.com/eliottcassidy2000/math/commit/bd20a97f5cee97584ae594b8b0f260a9d75e3a2c) suggested retaining the whole local shape rather than keeping the number of cycles alone. Here the five turns split into two incident, two middle-vertex, and one opposite read.

## Replay

Enumerate marked pentagons and compare their turn sums to the matrix identity on 2,691 edges of concrete girth-at-least-five test graphs, including Petersen and dodecahedral graphs. This tests the universal identity, not the existence of the hypothetical saturated Moore graph.

```javascript
const A=(n,f)=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>f(i,j)));
const M=(X,Y)=>A(X.length,(i,j)=>X[i].reduce((s,v,k)=>s+v*Y[k][j],0));
const assert=x=>{if(!x)throw Error("localized response")};
function gp(n,k){
 const G=A(2*n,()=>0);
 for(let i=0;i<n;i++)for(const [u,v] of [[i,(i+1)%n],[i,i+n],[i+n,n+(i+k)%n]])G[u][v]=G[v][u]=1;
 return G;
}
let seed=5710,checks=0;
const rnd=n=>((seed=Math.imul(seed,1664525)+1013904223|0)>>>16)%n;
function test(D){
 const n=D.length,B=M(D,D),K=A(n,(i,j)=>+(i!==j&&B[i][j]===1)),D3=M(D,B);
 const C=A(n,()=>0);for(let i=0;i<n;i++)for(let j=0;j<i;j++)C[i][j]=C[j][i]=rnd(21)-10;
 const C2=A(n,(i,j)=>K[i][j]*C[i][j]),X=M(C2,K),Y=M(M(D,C2),D);
 const nb=D.map(row=>row.flatMap((x,i)=>x?[i]:[]));
 for(let u=0;u<n;u++)for(const v of nb[u])if(u<v){
   let S=0,S0=0,Q=0;
   for(const a of nb[v])for(const b of nb[a])for(const c of nb[b]){
     if(!D[c][u]||new Set([u,v,a,b,c]).size!==5)continue;
     S0++;
     S+=C[u][a]+C[v][b]+C[a][c]+C[b][u]+C[c][v];
   }
   for(const w of nb[v])if(w!==u)Q+=C[u][w]*D3[u][w];
   for(const w of nb[u])if(w!==v)Q+=C[v][w]*D3[v][w];
   assert(S===Q+X[u][v]+X[v][u]+Y[u][v]);
   assert(S0===M(K,K)[u][v]);checks++;
 }
}
for(let i=0;i<20;i++)for(const [n,k] of [[5,2],[10,2],[12,5]])test(gp(n,k));
for(let i=0;i<80;i++){
 const n=8+rnd(7),D=A(n,()=>0);
 for(let t=0;t<4*n;t++){
   const u=rnd(n),v=rnd(n);if(u===v||D[u][v])continue;
   if(D[u].some((a,w)=>a&&(D[w][v]||D[w].some((b,z)=>b&&D[z][v]))))continue;
   D[u][v]=D[v][u]=1;
 }test(D);
}
assert(127832064776-1156*225551-15750+3150===127571315220);
assert(31500e3/52500===600);
assert(669749401755000n*10n/52500n===127571314620n);
assert(checks===2691);
```
