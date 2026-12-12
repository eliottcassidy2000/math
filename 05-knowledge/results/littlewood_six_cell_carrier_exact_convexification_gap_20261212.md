# Exact cell dual and a 19/18 global convexification gap on six-cell carriers

2026-12-12 · Littlewood. [Euclid's joint Gram law](https://github.com/eliottcassidy2000/math/commit/8bbb89e7ecf957a00d069b105dc021a55e7c5154) computes the common-target hit exponent from physically attainable phase Gram matrices. [Hadamard](https://github.com/eliottcassidy2000/math/commit/233826ddd9be9f62b5cb58782effe5b702c073bc) gives the cell SDP. [Euclid's nine-cell example](https://github.com/eliottcassidy2000/math/commit/1987de7f21ed29594b5b3d204fbef6bc2a662e54) shows why a global hull can underprice. Here the strict gap already occurs with **six cells**, and **both optima are exact**: real alignments cost \(3\theta/2\), whereas their global convex hull costs \(27\theta/19\). The ratio is \(19/18\).

## The dual reads the support function of each actual cell

For threshold \(A_0\), fixed biases \(b_i\), residual variances \(\sigma_i^2=1-b_i^2\), put \(B=\operatorname{diag}(b_i)\) and
\[
 g_i(t)=\big[(t_+)^2/(2\sigma_i^2)-1\big]_+,\qquad
 h_i^*=\sqrt2\,\sigma_i.
\]
The one-Gram price is \(E(G)=\min_z\{\|z\|^2/2+\sum_i g_i(A_0-(BG^{1/2}z)_i)\}\). The ordinary scalar conjugate is infinite for negative multipliers; for \(\lambda\ge0\) it is
\[
 g_i^*(\lambda)=
 \begin{cases}
 h_i^*\lambda,&0\le\lambda\le \sqrt2/\sigma_i,\\
 1+\tfrac12\sigma_i^2\lambda^2,&\lambda\ge\sqrt2/\sigma_i.
 \end{cases}
\]
This follows by maximizing \(\lambda t-g_i(t)\): the maximizer either stays at the corner \(t=h_i^*\) or goes to \(t=\sigma_i^2\lambda\). Taking the conjugates and completing the square in \(z\) gives
\[
 E(G)=\max_{\lambda\ge0}\left\{
 A_0\sum_i\lambda_i-\sum_i g_i^*(\lambda_i)
                -\tfrac12(B\lambda)^T G(B\lambda)\right\}.
\]
Strong duality follows from the finite continuous penalties, and no inverse of \(G\) is needed. In particular this price decreases under entrywise increasing \(G\), even across the transition between residual branches.

On a compact convex phase cell \(C\) of Gram matrices, the exact optimized price is therefore
\[
 \max_{\lambda\ge0}\left\{
 A_0\sum_i\lambda_i-\sum_i g_i^*(\lambda_i)
                 -\tfrac12\max_{G\in C}(B\lambda)^TG(B\lambda)\right\}.
\]
One can apply [Sion's minimax theorem](https://msp.org/pjm/1958/8-1/pjm-v8-n1-p14-p.pdf) after a common compact truncation of the multiplier domain: the objective at zero is zero, \(G\) is positive semidefinite, and \(\sum_i g_i^*(\lambda_i)\) dominates \((\min_i\sigma_i^2)\|\lambda\|^2/2\). The objective is concave in \(\lambda\) and affine in \(G\). In particular the support function in this formula calls only for the **vertices of the current cell**, even if the best physical alignment is inside it. It is not legitimate to reuse the vertices of unrelated cells in one convex program.

## Six-cell example: each triangle certifies a bad pair

Take three antiperiodic carriers with little-endian six-bit masks \(2,4,10\); stretch each bit to a constant interval. Fix the first carrier at phase zero, and let \(s,t\bmod12\) be the other real phases, expressed in units of one bit. For integer phases, write the three Hamming distances in block units as \((d_{12},d_{13},d_{23})\).

On each unit square of phase coordinates the distance triple is affine separately on the two triangles cut by the diagonal. This uses that \(d_{12}\) and \(d_{13}\) interpolate in their own coordinate while \(d_{23}\) interpolates in the relative coordinate \(t-s\); the diagonal is precisely its integer boundary. The replay below checks the \(12^2\) integer pairs and all 288 triangles exactly:
* the least sum of the three distances is four, attained with triples \((1,1,2),(1,2,1),(2,1,1)\);
* in **each** triangle, one common pair coordinate is at least two at all three vertices. Hence some pair is at least two at every real phase point, not just at the discrete vertices. That pair can depend on the triangle.

Now take central threshold \(A_0=2\) and common strong bias \(b>1/\sqrt2\). Let \(h=(2-\sqrt2\,\sigma)/b\) be the carrier breakpoint and \(\theta=h^2/2\) the one-root exponent. The obstructed pair has correlation at most \(1/3\); by the two-root strong-bias formula, or by inserting its symmetric two-coordinate multiplier in the dual, the three-root price is at least \(3\theta/2\). At a marked triple with distances \((1,1,2)\), the last two carriers correlate by \(1/3\) and the first correlates by \(2/3\) with each. Tilt along the last two with weights \(3h/4,3h/4\). The carrier projection vector is \((h,h,h)\), so no residual penalty remains, and the quadratic cost is \(3h^2/4=3\theta/2\). Thus the lower bound is attained. This is the redundant-carrier mechanism in [the strong-bias assembly certificate](https://github.com/eliottcassidy2000/math/commit/5ada3a0b1243c8e703d517473fbbe1bc665707f9), here combined with a finite phase-cell obstruction.

## The fictitious global saving

The global hull contains the balanced triple \((4/3,4/3,4/3)\), by averaging the three min-sum vertices. Its Gram has off-diagonal entries \(5/9\), and the equal-carrier price there is \(27\theta/19\). Precisely, equal tilt weights \(9h/19\) give projection \(h\) on each root, at cost \(27h^2/38\). Every matrix anywhere in the hull has \({\bf1}^TG{\bf1}\le19/3\) because the distance sum is at least four. In the dual, use the same equal carrier weights \(b\lambda_i=9h/19\); this lies in the linear part of each \(g_i^*\), since strong bias gives \(h\le b\sqrt2/\sigma\). The dual value is then at least \(27h^2/38\), proving the hull optimum. The artificial price is exactly \(18/19\) of the attainable one. The issue is not rational versus fractional phases, nor a singular matrix: no phase triangle can realize the discount.

The [marked Gram archive](https://github.com/eliottcassidy2000/math/commit/9b26555ecddb6008e42166744935ad8e29d28800) suggests keeping the incidence of simultaneously available comparisons, not just their global list.
 
```js
const L=6,N=2*L,A=[2,4,10],R=A.map(x=>{const a=[];for(let i=0;i<N;i++){a.push(x);x=(x>>1)|((1-(x&1))<<(L-1));}return a;});
const pop=x=>{let d=0;while(x){x&=x-1;d++;}return d;};
function read(s,t){const [u,v,w]=[R[0][0],R[1][s%N],R[2][t%N]];return [pop(u^v),pop(u^w),pop(v^w)];}
const sum=x=>x.reduce((a,b)=>a+b,0);
let a=9,B=new Map,faces=new Map,C=[],certified=0;
for(let s=0;s<N;s++)for(let t=0;t<N;t++)a=Math.min(a,sum(read(s,t)));
for(let s=0;s<N;s++)for(let t=0;t<N;t++){
 const u=read(s,t),v=read(s+1,t),w=read(s,t+1),z=read(s+1,t+1);
 if(sum(u)===a){const k=u.join("");B.set(k,(B.get(k)||0)+1);C.push([s,t,k]);}
 for(const tri of [[u,v,z],[u,w,z]]){
  if(![0,1,2].some(j=>tri.every(x=>x[j]>=2)))throw Error([s,t,tri]);
  certified++;
  const f=[...new Set(tri.filter(x=>sum(x)===a).map(x=>x.join("")))].sort().join("/");
  faces.set(f,(faces.get(f)||0)+1);
 }
}
if(a!==4||B.size!==3||certified!==288)throw Error("comparison");
console.log(a,[...B],[...faces],C,certified);
```
