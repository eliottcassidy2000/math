# Sharp amplitude and total cost of robust Monge floors on full rectangles

On a full \(m\times n\) mask, add nonnegative integer increments \(X_{ij}\) above a common floor \(h\), with independent subsequent perturbations in \([-h,h]\). Put \(D=4h+1\). Require the same named row/column orders to witness robustness: every adjacent mixed difference
\[
 X_{ij}+X_{i+1,j+1}-X_{i+1,j}-X_{i,j+1}
\]
is at least \(D\). As in the [two-row and full-rectangle floor construction](https://github.com/eliottcassidy2000/math/blob/4fbdfe56139b5e7e7627b26c7b4015d9014e846d/research/littlewood-robust-tropical-two-row-exact-floor-budget.md), every perturbed minor then has a unique reverse-order cheapest matching. Within this fixed-order certificate class the exact minimum largest increment is
\[
 \left\lceil D(m-1)(n-1)/2\right\rceil.
\]
The exact minimum total increment is
\[
 Dmn\left(\frac{(m-1)(n-1)}4-\frac1N\sum_{k=0}^{N-1}
   \left\lfloor\frac{mk}{N}\right\rfloor
   \left\lfloor\frac{n(N-1-k)}{N}\right\rfloor\right),
 \qquad N=\operatorname{lcm}(m,n).
\]
In particular the square \(m=n=r\) costs \(Dr^2(r^2-1)/12\) in total. The two optima below are separate constructions.

## Minimum amplitude

Summing all mixed differences gives a four-corner difference of at least \(D(m-1)(n-1)\). If all entries lie in \([0,B]\), that difference is at most \(2B\), giving the lower bound. For attainment, start with \(Dij-\lfloor D(m-1)j/2\rfloor\) in zero-based coordinates. Each row is monotone: successive changes in the rounded term are the two nearest integers to \(D(m-1)/2\). Its range is the absolute endpoint difference, at most \(\lceil D(m-1)(n-1)/2\rceil\). Subtract each row's minimum. The changes are only row and column potentials, so every adjacent mixed difference is exactly \(D\).

## Minimum total

Write \(X_{ij}=Dij+Y_{ij}\), where every adjacent mixed difference of \(Y\) is nonnegative. Compare independent uniform row and column indices to the anti-ordered coupling in the formula. A two-dimensional telescoping sum expresses \(Y_{ij}\) as row and column terms plus a sum of its nonnegative adjacent mixed differences times indicators of upper-right threshold rectangles. For each threshold event with marginal probabilities \(p,q\), the anti-ordered coupling attains the lower intersection probability \(\max(0,p+q-1)\), no larger than the independent probability \(pq\). Thus the independent expectation of \(Y\) is at least its anti-ordered expectation. Since \(X\ge0\), the displayed total is a lower bound.

To attain it, let \(t_i\) be the smallest column in the anti-ordered support of row \(i\). This is at least the largest column in the support of row \(i+1\), and the \(t_i\) are nonincreasing. Define integer row potentials \(u_0=0,\ u_{i+1}-u_i=-Dt_i\). At a fixed column, consecutive row costs \(Dij+u_i\) differ by \(D(j-t_i)\), so a row supported by the anti-ordered coupling minimizes the column cost. Subtract the column minima. The resulting \(X\) is nonnegative, has mixed differences exactly \(D\), and vanishes on the anti-ordered support. Both inequalities in the lower bound are equalities. For a square that support is simply \(j=r-1-i\).

The restriction to a single Monge order matters. For example in size 3 the matrix with diagonal 0 and off-diagonal \(D\) has robust unique minima on all named minors, but amplitude \(D\), smaller than the Monge optimum \(2D\). The \(2\times2\) differences have margin at least \(D\), and the \(3\times3\) optimum wins by at least \(2D>6h\). Thus the rectangle formulas are not advertised as unrestricted matching-floor optima.

The replay verifies the two exact constructions on 1,587 dimension/margin choices, including every adjacent inequality and every anti-ordered support entry. This is ordinary valuation design, not a descent construction.

```js
let count=0;const gcd=(a,b)=>b?gcd(b,a%b):a;
for(let m=2;m<=24;m++)for(let n=2;n<=24;n++)for(const D of [1,5,9]){
 const a=m-1,b=n-1,N=m*n/gcd(m,n),anti=Array.from({length:N},(_,k)=>[Math.floor(m*k/N),Math.floor(n*(N-1-k)/N)]);
 const amp=Array.from({length:m},(_,i)=>{
  const row=Array.from({length:n},(_,j)=>D*i*j-Math.floor(D*a*j/2)),u=Math.min(...row);
  return row.map(x=>x-u);
 });
 if(Math.max(...amp.flat())!==Math.ceil(D*a*b/2))throw Error("amplitude");
 const U=[0];
 for(let i=0;i<a;i++){
  const j=Math.min(...anti.filter(([r])=>r===i).map(([,j])=>j));
  U.push(U.at(-1)-D*j);
 }
 const G=Array.from({length:n},(_,j)=>Math.min(...U.map((x,i)=>D*i*j+x)));
 const tot=U.map((u,i)=>G.map((g,j)=>D*i*j+u-g));
 if(anti.some(([i,j])=>tot[i][j]!==0))throw Error([m,n,D,'transport']);
 const expected=D*(m*n*a*b/4-m*n/N*anti.reduce((s,[i,j])=>s+i*j,0));
 if(tot.flat().reduce((a,b)=>a+b,0)!==expected)throw Error([m,n,D,'cost']);
 for(const T of [tot,amp])for(let i=0;i<a;i++)for(let j=0;j<b;j++)
  if(T[i][j]+T[i+1][j+1]-T[i+1][j]-T[i][j+1]!==D)throw Error("cross");
 count++;
}
console.log(count);
```
