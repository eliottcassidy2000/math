# Pentagons read crossed corners; hexagons also read paired-address collisions

In the conditional two-blind degree-57 Moore grid, let $D$ be the unmarked 2,688-cell graph. For any matched cells $(i,j),(i',j')$, count how many of $(i,j'),(i',j)$ are marked; sum over all 224 pairs to get $K$. Let $H_{\rm full}=F^\top P F$ on all 112 row/column labels, with $F$ the incidence of marked cells with their two labels and $P$ the matching swap. Define the paired-address collision count
$$
 L=\sum_{a<b}\binom{(H_{\rm full})_{ab}}2.
$$
The exact unordered simple cycle counts are
$$
 C_5(D)=19{,}405{,}120-K,\qquad
 C_6(D)=715{,}817{,}760+5K+L.
$$
Thus the first potentially pairing-sensitive moment reads one crossed-corner statistic, and the next reads a separate pair-collision statistic. These are identities for any actual grid in the conditional class, not existence claims.

## Calculation

Use [Littlewood's characteristic factorization](https://github.com/eliottcassidy2000/math/commit/1d4bb52adb942ea1c37ce415da4a244f67d46b23) and [Hadamard's linearization](https://github.com/eliottcassidy2000/math/commit/77149544d1c8123d7f24f6809cc5fd3e1b0e0e7d). On the $n=110$ row and column contrasts, write $G=F^\top F$ and $H=F^\top P F$. The residual polynomial is
$$
 z^{3n}\det\bigl(I+3z^{-1}I+(2I-G)z^{-2}+(H-G)z^{-3}\bigr).
$$
The residual $s$-th power sum is $-s$ times the coefficient of $z^{-s}$ in the logarithm of the normalized determinant. Expand $\operatorname{tr}\log(I+X)$ formally (cyclic permutations inside a trace are legitimate even when $G,H$ do not commute). At orders five and six this gives
$$
\begin{aligned}
 s_5={}&-33n-40\operatorname{tr}G-35\operatorname{tr}H-10\operatorname{tr}G^2-5\operatorname{tr}(GH),\\
 s_6={}&65n+96\operatorname{tr}G+90\operatorname{tr}H+36\operatorname{tr}G^2
 +30\operatorname{tr}(GH)+2\operatorname{tr}G^3+3\operatorname{tr}H^2.
\end{aligned}
$$
All lower walk counts are fixed by zero diagonal, degree 46 and girth at least five.

The full $G$ has blocks $8I,X,X^\top,8I$, where $X$ is the 56-by-56 marked-cell indicator with 448 ones. On the two-dimensional space of row and column constants, both full forms act by the matrix with all entries 8, of eigenvalues 16 and 0. Therefore the contrast traces of $G,G^2,G^3$ are $880,7808,74752$. The full $H$ has diagonal zero because paired cells occupy different rows and columns, so $\operatorname{tr}H=-16$. The only contribution to the full mixed trace comes from the two off-diagonal blocks, giving $2K$. Each unordered matched pair contributes one to four unordered label pairs, so $\sum_{a<b}(H_{\rm full})_{ab}=896$ and $\operatorname{tr}H_{\rm full}^2=1792+4L$. After removing the constants this gives
$$
 \operatorname{tr}(GH)=2K-256,\qquad \operatorname{tr}H^2=1536+4L.
$$

Add the fixed spectral terms $46^s+1170\cdot7^s+960(-8)^s+113(-2)^s$ to the residual moments. At length five every closed walk traces a pentagon (ten starts and directions). At length six a closed walk either traces a simple hexagon (twelve starts and directions) or reduces completely by deleting immediate reversals: a nonempty reduced cyclic walk of length below six would have to be a triangle or quadrilateral, by parity. For a vertex of a regular girth-five graph of degree $r$, the backtracking walks of length six are counted by the five Dyck shapes, giving $r^3+2r^2(r-1)+2r(r-1)^2$. Subtract this with $r=46$ at each of 2,688 vertices and divide by twelve. Substitution gives the stated constants.

## Checks

The trace identities matched direct integer matrix powering for 120 pairs of integer couplings. Littlewood's degree-seven Hoffman–Singleton witness provides an independent graph control: its complement is itself a matching, the marked addresses have $K=L=0$, and its fifth and sixth residual moments predicted by the contrast forms are $-2220$ and $6770$. Both agree with the direct moments of the two 36- and 18-cell graphs via the exact deletion transfer.

```js
function pairTraceCheck(){
 const mul=(A,B)=>A.map(r=>r.map((_,j)=>r.reduce((s,t,i)=>s+t*B[i][j],0)));
 const tr=A=>A.reduce((s,r,i)=>s+r[i],0),tp=A=>A.map((r,i)=>r.map((_,j)=>A[j][i]));
 const power=(A,k)=>{let B=A;for(let i=1;i<k;i++)B=mul(B,A);return tr(B)};
 let seed=31;
 const rand=()=>((seed=Math.imul(seed,1664525)+1013904223>>>0)%7)-3;
 for(let rep=0;rep<120;rep++){
  const n=1+rep%5, mat=()=>Array.from({length:n},()=>Array.from({length:n},rand)), U=mat(),V=mat();
  const A=mul(U,tp(U)),B=mul(V,tp(V)),G=A.map((r,i)=>r.map((a,j)=>a+B[i][j])),H=A.map((r,i)=>r.map((a,j)=>B[i][j]-a));
  const W=Array.from({length:3*n},(_,i)=>Array.from({length:3*n},(_,j)=>{
   const [a,b]=i<j?[i,j]:[j,i];
   if(a===b)return a<n?-1:a<2*n?0:-2;
   return a<n?(b<n?0:b<2*n?U[a][b-n]:V[a][b-2*n]):0;
  }));
  const g=tr(G),h=tr(H),g2=power(G,2),g3=power(G,3),gh=tr(mul(G,H)),h2=power(H,2);
  if(power(W,5)!==-33*n-40*g-35*h-10*g2-5*gh)throw Error('fifth');
  if(power(W,6)!==65*n+96*g+90*h+36*g2+30*gh+2*g3+3*h2)throw Error('sixth');
 }
}
pairTraceCheck();
```
