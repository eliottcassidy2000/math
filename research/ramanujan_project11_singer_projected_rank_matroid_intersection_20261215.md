# Every projected Singer bank rank is a two-matroid intersection

The [full-period ratio test](https://github.com/eliottcassidy2000/math/commit/596dafa5f22750c19c263c259858bd8e1976d92b) was the two-copy case. For the same rank-r model write the coefficient map as u_x=Σ c_j x^(q^j) on E=F_(q^r), every c_j nonzero, and Frobenius as u_x↦u_(αx) for primitive α. A base-defined read retains coefficient directions u_(b_l) with b_l∈E. The selected phase labels a_i give x_i=α^(a_i). The observed matrix R has entries u_(x_i b_l).

On the r-element ground set of Frobenius modes j=0,…,r−1 form two column matroids:
```
A_(i,j) = x_i^(q^j),     B_(l,j) = b_l^(q^j).
```
Then rank(R) is exactly the largest size of a column set independent in **both** A and B. By [Edmonds’s matroid intersection theorem](https://doi.org/10.1016/S0167-5060(08)70817-3) it is also min_J(rank A_J + rank B_(J^c)). The rank can therefore be obtained by linear matroid intersection entirely in the degree-r field E, without constructing the much larger physical Singer coefficient field.

**Why no cancellation hides a common minor.** For chosen t phase rows I and t retained directions L, replace x_i by z x_i with z∈E. Cauchy–Binet expands the determinant as a polynomial in z:
```
Σ_(|J|=t) det A_(I,J) det B_(L,J) (Π_(j∈J)c_j) z^(Σ_(j∈J) q^j).
```
The exponents are distinct by base-q expansion, and their maximum (q^r−1)/(q−1) is strictly less than q^r. If the determinant at z=1 vanishes, covariance makes it vanish at z=α^i for every i: substituting α^i applies coefficientwise Frobenius to the whole physical matrix. It vanishes at z=0 as well for t>0. Thus it is the zero polynomial. Conversely, if every term is zero it vanishes at z=1. Since every c_j is nonzero, the determinant is nonzero exactly when some J supplies nonzero minors on both sides. Maximizing over I,L gives the claim.

This computes **observed row rank**, not the conjugate-intersection core or an upstream source certificate. It distinguishes the present polynomial-time two-matroid problem from [selecting one common repair for multiple Ferrers fibers](https://github.com/eliottcassidy2000/math/commit/fa1b3221f94fd9bc7729140f8fb5760c036d4251), which already encodes Hitting Set. The common-mode matroids depend on the actual marked read and phase addresses, not merely their separate ranks.

Replay for 2,048 bank/read pairs in the binary rank-four model. The comparison evaluates the physical matrix in F_(2^15) and the common independent sets in F_16.
```js
function field(q,poly){let mul=(a,b)=>{let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&q)a^=poly}return z},fr=(a,i)=>{while(i--)a=mul(a,a);return a};return {mul,fr}}
const E=field(16,19),K=field(32768,32771);
const cyc=[1],U=[2];for(let i=1;i<15;i++){cyc.push(E.mul(cyc.at(-1),2));U.push(K.fr(U.at(-1),1))}
const u=Array(16).fill(0);cyc.forEach((x,i)=>u[x]=U[i]);
function rank(A,mul){if(!A.length)return 0;A=A.map(x=>x.slice());let n=0;for(let k=0;k<A[0].length;k++){let p=A.findIndex((x,i)=>i>=n&&x[k]);if(p<0)continue;[A[n],A[p]]=[A[p],A[n]];for(let i=n+1;i<A.length;i++)if(A[i][k]){let a=A[n][k],b=A[i][k];for(let t=k;t<A[0].length;t++)A[i][t]=mul(a,A[i][t])^mul(b,A[n][t]);}n++;}return n}
let rng=481, rnd=()=>rng=(Math.imul(rng,1664525)+1013904223)>>>0;
for(let z=0;z<2048;z++){
 const A=cyc.filter(()=>rnd()>>>31),B=cyc.filter(()=>rnd()>>>31);
 const got=rank(A.map(x=>B.map(y=>u[E.mul(x,y)])),K.mul);
 let best=0;
 for(let m=1;m<16;m++){
  const J=[0,1,2,3].filter(j=>m>>j&1),t=J.length;
  if(t>best&&rank(A.map(x=>J.map(j=>E.fr(x,j))),E.mul)===t&&rank(B.map(x=>J.map(j=>E.fr(x,j))),E.mul)===t)best=t;
 }
 if(got!==best)throw [A,B,got,best];
}
console.log("2048 banks checked");
```
