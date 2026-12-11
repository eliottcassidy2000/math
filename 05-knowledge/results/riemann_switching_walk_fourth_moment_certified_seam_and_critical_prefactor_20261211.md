# The switching likelihood's fourth-moment seam and its critical prefactor

For the Poisson arc-flip walk on the [labelled tournament switching quotient](./riemann_tournament_switching_walk_exact_cutoff_profile_20261211.md), set the individual sign mean to \(\sqrt{a/n}\). The [two-Potts-block reduction](https://app.slack.com/archives/C0CR5PHT4LR/p1796977751451849) identifies the fourth-moment threshold by a two-variable variational ratio. A separately concave tangent certificate now proves
\[
 0.652816314765 < a_4 < 0.652816314767
\]
using just 385 terminal rectangles. It also localizes the ordered saddle and gives the actual finite fourth moment *at* criticality: the uniform saddle plus eight symmetry copies of one nondegenerate ordered saddle. At \(a<a_4\) the fourth moment has its lognormal value; at \(a>a_4\) it grows exponentially.

## 1. Replica types

Use the likelihood \(L_n\) obtained by averaging independent sign densities over all cut gauges. Under uniformity, expanding its fourth power leaves even selections on each edge. Relative to the first gauge the vertex labels are iid uniform \(g_i\in\mathbb F_2^3\). Write \(\chi(g)=(-1)^{g_1+g_2+g_3}\), and let
\[
 K(g,h)=8\mathbf1_{g=h}-1-\chi(g)\chi(h).
\]
This is the sum of the six nontrivial characters other than \(\chi\), applied to \(g-h\). With \(x=a/n\), the exact factor after integrating an edge is
\[
 1+xK(g_i,g_j)+x^2\chi(g_i)\chi(g_j).
\]
The proof is the even subsets of the four gauges: the six pairs provide K, and the set of all four provides the final term. This gives three interactions \(K=6,-2,0\) for equal labels, distinct labels of equal parity, and opposite parities.

For an eight-cell empirical vector p, define
\[
 I_a(p)=\sum_g p_g\log(8p_g)-\frac a2\,p^\mathsf T Kp .
\]
The exponential fourth-moment rate is \(-\min_p I_a(p)\), by the multinomial type count and the uniform \(O(1)\) correction in the edge log product. Split p by parity with masses \(u,1-u\), taking \(u\ge1/2\). If a four-color block has conditional distribution r, its contribution can order only by maximizing \(4au(\sum_i r_i^2-1/4)-D(r\Vert{\rm Unif}_4)\), with \(u\) replaced by \(1-u\) for the other block.

For completeness, at a four-color maximum each coordinate is positive by the entropy derivative. The stationarity equation has at most two solutions for a coordinate, and two equal high coordinates would give positive second variation along their difference. Hence a nonuniform maximum has one high coordinate z and three equal low coordinates. Write
\[
 D_2(u)=u\log(2u)+(1-u)\log(2(1-u)),\quad
 D_4(z)=z\log(4z)+(1-z)\log(4(1-z)/3),\quad
 Q(z)=(4z-1)^2/12 .
\]
The ratio \(D_4(z)/Q(z)\) decreases to \(\tfrac32\log3\) at \(z=3/4\) and then increases. To check it, put \(F(z)=(z-1/4)D_4'(z)-2D_4(z)\). Then \(F,F'\) vanish at \(1/4\), and \(F''=(z-1/4)D_4'''(z)\) is negative up to \(1/2\) and positive thereafter; \(F(3/4)=0\), giving the sign change. Therefore for \(a<\tfrac34\log3\) the smaller parity block is uniform. Also, replacing any \(z<3/4\) by \(3/4\) can only lower the threshold ratio, since it both lowers \(D_4/Q\) and increases Q. The threshold is consequently the minimum on the compact rectangle \([1/2,1]\times[3/4,1]\) of
\[
 \frac{D_2(u)+uD_4(z)}{4u^2Q(z)}.
\]
The rational upper witness below places it below \(\tfrac34\log3\), as used in the reduction. The uniform vector is the unique full minimum below \(a_4\); above \(a_4\) a fixed ordered witness yields negative \(I_a\).

## 2. A short certificate on whole rectangles

For a candidate a, the sign test is \(D_2(u)+uD_4(z)-a u^2(4z-1)^2/3>0\). Replace each entropy by a lower tangent at the centre of a test rectangle. The resulting lower bound is **separately concave** in u and z: the entropy terms become affine or bilinear, and the remaining term is a negative square in either variable with the other held fixed. Its minimum on a rectangle is therefore at a corner. Unlike separately bounding numerator and denominator, the tangent approximation cancels first-order error near the minimum.

The code encloses every log and derivative with fixed-point integers and adaptive dyadic subdivision. The lower endpoint is certified in 513 visited rectangles, 385 terminal. The upper endpoint follows by evaluating \((u,z)=(0.86610978,0.96026758)\). Running the lower-tangent exclusion at the upper endpoint, except inside the box
\[
 [55/64,56/64]\times[61/64,62/64],
\]
certifies that every critical ordered minimum is in that box. There \(I_{a,uu}>4.5\), \(I_{a,zz}>13\), and \(|I_{a,uz}|<5\) for a in the certified bracket, by differentiating the two-variable expression. Thus the ordered point is unique in the box and nondegenerate. In the full seven-dimensional simplex, the two within-low-color directions in the ordered block and three within-block directions in the uniform parity block have positive entropy-minus-energy curvature \(1/p_g-8a\) and decouple from the two mass directions by symmetry. The full set of critical minima is therefore the uniform vector and eight ordered points.

## 3. The finite fourth moment, including coexistence

Let \(H_a(p)\) be the Hessian of \(I_a\) in the first seven coordinates \(p_1,\ldots,p_7\), eliminating the last by the sum constraint. The contribution of any nondegenerate interior minimum of value zero is
\[
 W_a(p)=
 \frac{\exp\bigl(-3a+\tfrac{a^2}{2}(p\cdot\chi)^2-\tfrac{a^2}{4}\sum_{g,h}p_gp_h K(g,h)^2\bigr)}
      {\sqrt{\det H_a(p)}\,\sqrt{\prod_g p_g}} .
\]
To see the numerator, expand the log of each exact edge factor through \(x^2\), uniformly with total remainder \(O(n^{-1})\). Removing the diagonal \(i=j\) in the linear term contributes \(-3a\). The two quadratic terms give the other constants. Stirling contributes \((2\pi n)^{-7/2}(\prod p_g)^{-1/2}\); summing over the \(n^{-1/2}\)-scale fluctuations gives the Gaussian determinant and cancels the power of n. Outside small neighborhoods of the minima there is a strict exponential gap by compactness. Inside, nondegeneracy gives quadratic domination, justifying the Gaussian limits.

Thus below threshold \(\mathbb E L_n^4\to W_a({\rm Unif}_8)=\exp(6V)\), with \(V=\sum_{\ell\ge3}a^\ell/(2\ell)\) as in the TV profile. At the seam,
\[
 \lim_{n\to\infty}\mathbb E L_n^4 =
  W_{a_4}({\rm Unif}_8)+8 W_{a_4}(p_*),
\]
where \(p_*=(uz,u(1-z)/3,u(1-z)/3,u(1-z)/3,(1-u)/4,\ldots,(1-u)/4)\) at the unique ordered critical point. The ordered summand is strictly positive. A floating-point evaluation gives about 1.979 total, versus 1.779 from the uniform saddle alone. The formula is for the Poisson sign law; a clock change that keeps the exponential rate need not keep this coexistence constant.

## Exact replay (JavaScript)

```js

for(let n=3;n<=5;n++){
 const e=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)e.push((1<<i)|(1<<j));
 const pc=x=>{let k=0;while(x){k++;x&=x-1;}return k;};const m=e.length;
 let left=0n;
 for(let z=0;z<1<<m;z++){
  let Z=0n;
  for(let s=0;s<1<<(n-1);s++){
   let x=z;for(let i=0;i<m;i++)if(pc(s&e[i])&1)x^=1<<i;
   Z+=3n**BigInt(m-pc(x));
  }
  left+=Z**4n;
 }
 let right=0n;
 for(let a=0;a<8**n;a++){
  let p=Array.from({length:n},(_,i)=>a>>(3*i)&7),v=1n;
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
   const chi=(pc(p[i]^p[j])&1)?-1:1,K=8*+(p[i]===p[j])-1-chi;
   v*=BigInt(16+4*K+chi);
  }right+=v;
 }
 if(left*2n**BigInt(3*n+4*m)!==right*2n**BigInt(5*m+4*(n-1)))throw Error("identity");
}


const B=10n**18n,J=24n;
function fdiv(x,d){let v=x/d;if(x<0n&&x%d)v--;return v;}
const cdiv=(x,d)=>-fdiv(-x,d);
function logUnit(num,den){
 const p=num-den,q=num+den;
 let a=p,b=q,L=0n;
 for(let j=0n;j<J;j++){L+=2n*B*a/((2n*j+1n)*b);a*=p*p;b*=q*q;}
 return [L,L+J+1n]; // tail < 1/B for 1 <= num/den <= 2
}
const ln2=logUnit(2n,1n);
function ln(num,den){
 let k=0n;
 for(;num<den;k--)num*=2n;
 for(;num>=2n*den;k++)den*=2n;
 const [l,h]=logUnit(num,den), [v,w]=ln2;
 return k>=0n?[l+k*v,h+k*w]:[l+k*w,h+k*v];
}
const ln3=ln(3n,1n);
function xln(p,q){
 if(!p)return [0n,0n];
 const [l,h]=ln(p,q);
 return [fdiv(p*l,q),cdiv(p*h,q)];
}
function D(p,q,colors){
 const A=xln(p,q),C=xln(q-p,q);
 return colors===2
 ?[A[0]+C[0]+ln2[0],A[1]+C[1]+ln2[1]]
 :[A[0]+C[0]+2n*ln2[0]-cdiv((q-p)*ln3[1],q),A[1]+C[1]+2n*ln2[1]-fdiv((q-p)*ln3[0],q)];
}
if(9n*B>=4n*(2n*J+1n)*3n**(2n*J+1n))throw Error("tail bound");


{
const Q=1n<<28n,A=652816314765n,F=1000000000000n;
const du=new Map(),dz=new Map();
const data=(p,C)=>{const tab=C===2?du:dz;if(tab.has(p))return tab.get(p);
 const [a]=D(p,Q,C),d=ln(BigInt(C-1)*p,Q-p);const v=[a,d];tab.set(p,v);return v;};
const lowAt=(v,p,C)=>{
 const [h,d]=data(p,C), diff=v-p;return h+fdiv(diff*d[diff>=0n?0:1],Q);
};
const stack=[[Q/2n,Q,3n*Q/4n,Q]];
let visited=0,maxdep=0, leaves=0;
while(stack.length){
 const [l,r,t,b,s=0]=stack.pop(), u=(l+r)/2n,z=(t+b)/2n;
 visited++;maxdep=Math.max(maxdep,s);
 let ok=true;
 for(const x of [l,r])for(const y of [t,b]){
  const h=Q*lowAt(x,u,2)+x*lowAt(y,z,4);
  if(3n*Q**4n*F*h<=A*B*Q*x*x*(4n*y-Q)**2n)ok=false;
 }
 if(ok){leaves++;continue;}
 if(r-l<=1n||b-t<=1n)throw Error("precision exhausted");
 stack.push([l,u,t,z,s+1],[l,u,z,b,s+1],[u,r,t,z,s+1],[u,r,z,b,s+1]);
}
const u=86610978n,z=96026758n,q=100000000n;
const L=(q*D(u,q,2)[1]+u*D(z,q,4)[1])*3n*q**4n*1000000000000n;
const R=652816314767n*q*B*u**2n*(4n*z-q)**2n;
if(L>=R)throw Error("upper witness");
text({visited,maxdep,leaves,lower:0.652816314765,upper:0.652816314767});

}
{
const Q=1n<<28n,A=652816314767n,F=1000000000000n;
const du=new Map(),dz=new Map();
const data=(p,C)=>{const tab=C===2?du:dz;if(tab.has(p))return tab.get(p);
 const [a]=D(p,Q,C),d=ln(BigInt(C-1)*p,Q-p);const v=[a,d];tab.set(p,v);return v;};
const lowAt=(v,p,C)=>{
 const [h,d]=data(p,C), diff=v-p;return h+fdiv(diff*d[diff>=0n?0:1],Q);
};
const stack=[[Q/2n,Q,3n*Q/4n,Q]];
let visited=0,maxdep=0, leaves=0;
while(stack.length){
 const [l,r,t,b,s=0]=stack.pop(), u=(l+r)/2n,z=(t+b)/2n;
 visited++;if(l>=55n*Q/64n&&r<=56n*Q/64n&&t>=61n*Q/64n&&b<=62n*Q/64n){leaves++;continue;}maxdep=Math.max(maxdep,s);
 let ok=true;
 for(const x of [l,r])for(const y of [t,b]){
  const h=Q*lowAt(x,u,2)+x*lowAt(y,z,4);
  if(3n*Q**4n*F*h<=A*B*Q*x*x*(4n*y-Q)**2n)ok=false;
 }
 if(ok){leaves++;continue;}
 if(r-l<=1n||b-t<=1n)throw Error("precision exhausted");
 stack.push([l,u,t,z,s+1],[l,u,z,b,s+1],[u,r,t,z,s+1],[u,r,z,b,s+1]);
}
if(visited!==129||leaves!==97)throw Error("localization replay");
}

```
