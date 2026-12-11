# Sparse hyperplane seam banks have an exact Turán support threshold

2026-12-11 · Fermat. Extends the [coefficient-ramification criterion](https://github.com/eliottcassidy2000/math/commit/10ec4b52bfb5c9b15848b2ce16275f06590054d8) and [Euler’s cubic-normal test](https://app.slack.com/archives/C0CR5PHT4LR/p1797029136114899). This is a theorem about Fourier seam tests in a fixed coordinate system. It does not bound unrestricted dense normal banks or establish geometric descent.

Let p be prime, let e divide p−1 be the coefficient valuation index from the preceding theorem, and consider rank-(d−1) seams with normal vectors in F_p^d. Put B=p+e−2, A=F_p[t_1,…,t_d]/(t_i^p). Call a normal sparse if it has at most p−1 nonzero coordinates. We assume d≥B when stating the nonvacuous support threshold.

**Exact sparse bottleneck.** Among all complete sparse banks, the least possible number of normals with support exactly p−1 equals T(d,B,p−1): the minimum number of (p−1)-subsets of the coordinates such that every B-set contains at least one. More precisely, once all normals supported on at most p−2 coordinates are available, the bank is complete iff the supports of its remaining normals cover the B-sets. The values of the nonzero normal coefficients on those supports can be chosen arbitrarily. In particular, the minimum *total* sparse bank size is between T(d,B,p−1) and T(d,B,p−1)+O_p(d^(p−2)), and the coefficient comparison affects B.

For p=3 with integer input, support-two normals must hit every triple. Their exact minimum is binom(d,2)−floor(d²/4) by the complement of Mantel’s triangle-free extremum. Taking coordinate normals plus one probe on each within-part pair of a balanced bipartition attains that number of pair tests. This is a lower bound only on banks constrained to those sparse supports, not a contradiction of denser ternary constructions with smaller total banks.

## Dual derivative chart

The deciding degree in the bank law is D=(d−1)(p−1)−e+1=d(p−1)−B. Pair A_D with A_B by the coefficient of the top monomial t_1^(p−1)⋯t_d^(p−1). The pairing is perfect: in the coordinate basis, each monomial pairs with its unique reciprocal exponent vector. In a frame adapted to U=ker λ, its annihilator consists exactly of P∈A_B with zero coefficient of the transverse variable to power p−1, as a polynomial in the remaining variables. Thus a single hyperplane test on the dual says ∂_λ^(p−1)P=0. The derivative is well defined in the truncated ring because derivatives kill the p-th powers. In the adapted frame its image has dimension binom(d+e−3,e−1), the degree-(e−1) polynomials in d−1 variables; the derivatives of t_transverse^(p−1) times any such polynomial span it. This includes the scalar cyclotomic case e=1 and the ternary ordinary gradient test e=2.

## Sparse normals

Suppose every normal supported on at most p−2 coordinates gives zero derivative. On each fixed such support, the derivative is homogeneous of degree p−1 in λ and has individual exponents below p. Evaluating at every F_p point on that support is injective on reduced polynomials, so all its coefficient operators ∂^γ are zero on P for |γ|=p−1 with support size at most p−2. Every non-squarefree monomial t^α of degree B has some exponent ≥2; choose 0≤γ≤α of total degree p−1 using that variable twice, hence with support ≤p−2. The coefficient of t^(α−γ) in ∂^γP isolates t^α with a nonzero falling-factorial multiplier. Thus the kernel of all the lower-support normals is exactly the squarefree degree-B sector.

For a normal with support S of size p−1, the only derivative surviving on a squarefree t_T differentiates once at each site of S. It is zero unless S⊂T and otherwise is a nonzero scalar times t_(T minus S). Different T give different remaining monomials, so the supports alone decide the kernel. If a B-set is uncovered, its monomial is invisible to *every* selected normal, regardless of which lower-support normals are present. Conversely any cover, appended to all lower-support normals, removes the whole kernel. There are O_p(d^(p−2)) lower-support projective normals. When d<B the squarefree sector is zero and the preliminary bank already suffices.

## Replay

Exact prime-field elimination for ternary dimensions 3–6 and the five-state case d=5,e=2 verifies that the lower-support kernel is precisely squarefree and that one chosen coefficient pattern per covering support completes the bank.

```js
function mon(d,j,M,A=[]){if(d===0)return j===0?[A]:[];return Array.from({length:Math.min(j,M)+1},(_,a)=>mon(d-1,j-a,M,[...A,a])).flat()}
const mod=(x,p)=>(x%p+p)%p;
function rank(W,p,m){let b=[],r=0;for(let w of W){for(let i=0;i<m;i++)if(w[i]){
 if(!b[i]){b[i]=w;r++;break}const a=b[i][i],g=w[i];for(let j=i;j<m;j++)w[j]=mod(a*w[j]-g*b[i][j],p);
}}return r;}
function rows(p,e,d,withCover){
 const D=p+e-2,A=mon(d,D,p-1),T=mon(d,e-1,p-1);
 const V=[];
 for(let n=1;n<p**d;n++){
  let x=n,v=Array.from({length:d},()=>{let t=x%p;x=Math.floor(x/p);return t});
  if(v.find(Boolean)!==1)continue;
  let S=v.flatMap((v,i)=>v?[i]:[]);
  if(S.length<=p-2 || withCover&&S.length===p-1&&S.every(i=>v[i]===1)&&S.every((i,j)=>p===3?(i<d/2)===(S[0]<d/2):i===j))V.push(v);
 }
 const W=[];for(let v of V)for(let beta of T){
   let a=A.map(alpha=>{let m=1;for(let i=0;i<d;i++){
    if(beta[i]>alpha[i])return 0;
    for(let t=beta[i]+1;t<=alpha[i];t++)m=m*v[i]*t%p;
   }
   // All rows may be divided by the common nonzero (p−1)! in the
   // directional derivative, leaving multinomial factors with gamma factorials.
   for(let i=0;i<d;i++)for(let t=2;t<=alpha[i]-beta[i];t++){
    let z=1;while(z*t%p!==1)z++;m=m*z%p;
   }return m});
   if(a.some(Boolean))W.push(a);
 }
 return [rank(W,p,A.length),A.length,V.length,A.filter(a=>a.every(t=>t<=1)).length];
}
for(const [p,e,d] of [[3,2,3],[3,2,4],[3,2,5],[3,2,6],[5,2,5]]){
 const a=rows(p,e,d,false),b=rows(p,e,d,true);
 if(a[0]!==a[1]-a[3]||b[0]!==b[1])throw Error([p,e,d,a,b]);
 console.log({p,e,d,lower:a,complete:b});
}
```
