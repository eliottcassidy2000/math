# Five labels: stable exclusions for the nonplanar K3,3 core

**PROVED / FINITE-EXACT.** In the [shared-weight two-matroid formulation](https://github.com/eliottcassidy2000/math/blob/fd04ff2f4b2b78b2aab9387da315f9c24921d673/research/hadamard-gilbreath-k33-two-matroid-torsion-bound.md), set \(S=\sum a_e\), and compare the determinant with the [planar prism benchmark](https://github.com/eliottcassidy2000/math/blob/d56e00c141bb81f62b5eeeabbf4fc3f232392e5e/research/hadamard-gilbreath-five-label-planar-torsion-bound.md) \(3 S^4/256\). It suffices to consider one oriented root on each route, by separate linearity. The following exclusions concern these pure assignments:

* Nine distinct label edges, equal route weights: the exact determinant maximum, in units of \((S/9)^4\), is **60**. It stays below the prism when each route is within **4.8%** of the mean weight.
* A repeated label edge, equal weights: the label-graph tree polynomial is at most **69** in the same units, before discarding incompatible physical minors. It stays below the prism whenever every route is at most **2.5%** above the mean.
* At arbitrary weights, if two missing label edges are adjacent, the determinant is strictly below the prism, by an analytic bound. In particular, if a repeated-label assignment beats the prism, it must use exactly eight distinct edges, with the two missing edges disjoint.

These assertions do not resolve general far-from-uniform weights with nine distinct labels or the disjoint-missing-edge case.

## Unequal-weight exclusion for adjacent omissions

Complete the label support to \(K_5\) minus two adjacent edges and then average weights over its symmetry, using log determinant of the reduced weighted Laplacian. There is one low-degree vertex (A), a pair B to which it is not adjacent, and a pair C to which it is adjacent. Write \(x,y\) for the B and C internal weights, \(z\) for each B–C weight, and \(w\) for each A–C weight. Normalize \(S=x+y+4z+2w=1\). The tree polynomial is \(4wz(x+z)(2y+2z+w)\): the two pair-difference eigenvalues are \(2x+2z,2y+2z+w\), while the three-part quotient contributes a factor \(2wz\) after removing the global kernel. It is at most
\[
 2wz(1-3w/2-2z)^2
   =\frac23 u v (1-u-v)^2 \le \frac1{96},
 \qquad u=3w/2,\quad v=2z,
\]
by twice applying AM–GM. The physical polynomial is at most \(1/81\) at normalized weight. Thus the determinant is at most \(1/\sqrt{7776}<3/256\). Three missing edges always include an adjacent pair.

## Stability and exact census

For distinct labels, each Cauchy–Binet term changes by at most \(((1.048)^4-1)(S/9)^4\) from uniform, and there are at most 81 terms. Thus \(60+81((1.048)^4-1)<3\cdot9^4/256\). With a repeated edge all coefficients of the tree polynomial are nonnegative, hence the determinant is at most \(69(1.025)^4(S/9)^4<3S^4/256\).

The distinct-label census fixes one label edge at physical route 00, then quotients by the eight physical symmetries fixing that route (reversal of global orientation affects no absolute determinant). Fixing the sign on that route leaves 256 signings. The repeat bound enumerates all multisets of nine of the ten possible root edges and uses the graph Laplacian determinant. Here is exact JavaScript replay, with all entries and intermediate products small integers.
```js
function det(m){const [a,b,c,d,e,f,g,h,i,j,k,l,n,o,p,q]=m;
 return (a*f-b*e)*(k*q-l*p)-(a*g-c*e)*(j*q-l*o)+(a*h-d*e)*(j*p-k*o)
 +(b*g-c*f)*(i*q-l*n)-(b*h-d*f)*(i*p-k*n)+(c*h-d*g)*(i*o-j*n);}
const all=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)all.push([i,j]);
const roots=all.slice(1).map(([a,b])=>Array.from({length:4},(_,i)=>(i===a)-(i===b)));
const C=Array.from({length:9},()=>Array(4).fill(0));let q=0;
for(let i=1;i<3;i++)for(let j=1;j<3;j++,q++){
 C[3*i+j][q]=C[0][q]=1; C[3*i][q]=C[j][q]=-1;}
const aut=[];
for(const a of [[0,1,2],[0,2,1]])for(const b of [[0,1,2],[0,2,1]])for(let t=0;t<2;t++)
 aut.push(Array.from({length:9},(_,e)=>t?3*b[e%3]+a[e/3|0]:3*a[e/3|0]+b[e%3]));
let N=0,M=0;const p=[0],out=Array(16);
function rec(mask){
 if(p.length<9){for(let x=1;x<9;x++)if(!(mask>>x&1)){p.push(x);rec(mask|1<<x);p.pop()}return;}
 for(const a of aut)for(let i=0;i<9;i++){if(p[a[i]]<p[i])return;if(p[a[i]]>p[i])break;}
 N++;
 for(let s=0;s<256;s++){out.fill(0);for(let e=0;e<9;e++){
   const sign=e&&((s>>(e-1))&1)?-1:1;
   for(let i=0;i<4;i++)if(C[e][i])for(let j=0;j<4;j++)out[4*i+j]+=sign*C[e][i]*roots[p[e]][j];}
   M=Math.max(M,Math.abs(det(out)));}}
rec(1);
let count=0,repeat=0;const A=Array(16).fill(0);
function visit(i,left,r){
 if(i===10){if(!left){count++;if(r)repeat=Math.max(repeat,det(A));}return;}
 const [u,v]=all[i];
 function add(k){if(u<4)A[u*5]+=k;if(v<4){A[v*5]+=k;A[4*u+v]-=k;A[4*v+u]-=k;}}
 for(let k=0;k<=left;k++){visit(i+1,left-k,r||k>1);add(1);}add(-left-1);}
visit(0,9,false);
if([N,M,count,repeat].join()!=="5040,60,48620,69")throw [N,M,count,repeat];
```
This quantifies how far the nonplanar possibility must depart from equal weights before it can win. It concerns finite linear unread masks, not prime realizability or the Gilbreath conjecture.
