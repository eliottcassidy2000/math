# A linear electrical certificate for the nearest Mondrian contact wall

The [nonlinear wall projection](mondrian-24-contact-wall-forward-entropy-projection.md) gives the sharp distance. This independent argument decides *which wall wins* using five linear grounded-Laplacian solves and a scalar convex dual bound, without approximating any nonlinear optimum. It uses the [five-contact chart](mondrian-24-positive-area-contact-chambers.md) and the exact [forward entropy split](mondrian-finite-entropy-pythagoras.md).

Fix one axis and the original equal-area tiling, with positive edge lengths w. For a pinned axis variation x write q=diag(1/w) X_I x for the vector of relative length changes. Let B=diag(1/w) X_I, L=Bᵀ B, and c=e_u−e_v for the named wall x'_u=x'_v. With original gap d=x_v−x_u>0, the wall requires cᵀx=d. The electrical solution is x₀=d L⁻¹c/(cᵀL⁻¹c). It minimizes ||Bx||² with that wall constraint, and R=cᵀL⁻¹c is the grounded effective resistance between the two coordinate vertices. In every feasible chart the relative changes sum to zero, because the opposite axis is pinned and has heights proportional to 1/w at the original equal-area tiling. Hence the one-axis entropy is Σφ(q_i)/24, φ(t)=t−log(1+t).

Set q₀=Bx₀. For *every* variation x on the same wall, ⟨q₀,Bx⟩=||q₀||²=d²/R, by the normal equations. The scalar conjugate φ*(y)=−y−log(1−y) for y<1 yields the following certificate:
    
    24 D_min ≥ λ||q₀||² − Σ_i φ*(λ q₀,i)    if λ q₀,i<1 for all i.
    24 D_min ≤ Σ_i φ(q₀,i)                  if q₀,i>−1 for all i.

The lower bound is valid even if the electrical chart is not itself positive. The upper bound is its direct trial when positive. Take λ=1 on the width axis and 1/2 on the height axis. In the published order the five normalized minima are rigorously above 0.002021, 0.002108, 0.016526, 0.019707, 0.037736; the first is below 0.002093. Thus the 4–15 contact is unambiguously the first loss. These intervals are weaker than the nonlinear certificate, but suffice to order the winner and require no wall-by-wall nonlinear search.

This also gives a reusable proof rule for simultaneous walls: replace c by a matrix of contrasts and solve a reduced resistance system for the required gaps. If the linear constraints are consistent, the least-norm electrical relative change remains orthogonal to all admissible differences, so the same one-scalar Fenchel certificate applies. Rank-deficient contrasts are reduced to a basis. For example the first two width equalities cannot both hold because tile 4 would have zero width; the certificate is only applied to feasible positive walls. The lower score retains the whole signed edge profile, not just the resistance, which is why it certifies the narrow first-versus-second gap.

## Exact replay

Integer coordinate data come from the paired chart; rational Gaussian elimination and a rational atanh-series tail certify bounds, with conservative fixed-point rounding only at the final scalar additions.

```js
const G=[[[[0,1],[1,2],[2,13],[2,4],[4,13],[4,5],[5,13],[5,7],[7,12],[12,13],[7,11],[11,12],[7,10],[10,11],[1,3],[3,9],[9,10],[11,13],[3,6],[6,8],[8,9],[10,13],[0,6],[8,13]],[0,768,2048,2688,3456,5040,5376,6888,7168,9408,11088,12663,14588,16128]],[[[0,10],[0,6],[0,1],[1,6],[1,2],[2,6],[2,3],[3,6],[3,4],[3,7],[4,5],[4,7],[5,6],[5,9],[6,10],[6,8],[6,11],[7,9],[8,10],[8,12],[8,11],[9,11],[10,12],[11,12]],[0,630,1330,2130,3282,4818,6930,7890,8250,10450,11550,12210,13200]]];
const C=[[[2,3],[3,4],[7,9]],[[5,7],[6,9]]];

function gcd(a,b){while(b)[a,b]=[b,a%b];return a<0n?-a:a;}
function F(n,d=1n){n=BigInt(n);d=BigInt(d);const k=gcd(n,d)*(d<0n?-1n:1n);return [n/k,d/k];}
const A=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),N=a=>[-a[0],a[1]],S=(a,b)=>A(a,N(b)),M=(a,b)=>F(a[0]*b[0],a[1]*b[1]),D=(a,b)=>F(a[0]*b[1],a[1]*b[0]),abs=a=>a[0]<0n?N(a):a;
function solve(e,u,v){
 const [E,V]=G[e],n=V.length-2,T=Array.from({length:n},()=>Array.from({length:n+1},()=>F(0)));
 for(const [p,q] of E){const g=F(1,BigInt(V[q]-V[p])**2n);
 for(const [i,j] of [[p,q],[q,p]])if(i>0&&i<=n){T[i-1][i-1]=A(T[i-1][i-1],g);if(j>0&&j<=n)T[i-1][j-1]=S(T[i-1][j-1],g);}}
 T[u-1][n]=F(1);T[v-1][n]=F(-1);
 for(let j=0;j<n;j++){const d=T[j][j];for(let k=j;k<=n;k++)T[j][k]=D(T[j][k],d);
 for(let i=0;i<n;i++)if(i!==j){const t=T[i][j];for(let k=j;k<=n;k++)T[i][k]=S(T[i][k],M(t,T[j][k]));}}
 const R=S(T[u-1][n],T[v-1][n]), f=D(F(V[v]-V[u]),R);
 const x=[F(0),...T.map(z=>M(z[n],f)),F(0)];
 return E.map(([p,q])=>D(S(x[q],x[p]),F(V[q]-V[p])));
}
const B=10n**12n;
function upper(a){return a[0]*B/a[1]+1n;}
function lower(a){return a[0]*B/a[1]-1n;}
function upPhi(t){
 const z=D(t,A(F(2),t)),z2=M(z,z);
 if(z2[0]>=z2[1]||t[0]<=-t[1])throw Error("range");
 let p=z,L=F(0);
 for(let j=1;j<=23;j+=2){L=A(L,D(p,F(j)));p=M(p,z2);}
 return upper(A(S(t,M(F(2),L)),D(M(F(2),abs(p)),M(F(25),S(F(1),z2)))));
}
let k=0;const lo=[2021,2108,16526,19707,37736];
for(let e=0;e<2;e++)for(const [u,v] of C[e]){
 const q=solve(e,u,v),l=e?F(1,2):F(1);
 const low=q.reduce((b,x)=>b+lower(M(l,M(x,x)))-upPhi(N(M(l,x))),0n);
 const high=q.reduce((b,x)=>b+upPhi(x),0n);
 if(low<=BigInt(lo[k])*24n*10n**6n||k===0&&high>=2093n*24n*10n**6n)throw Error(k);
 k++;
}

```
