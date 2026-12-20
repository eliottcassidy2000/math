# Explicit values at all six unequal rational detunings

Let \(p,q\ge1\) be distinct and coprime. On shores \(b,c\to\infty\) with \(pc-qb=D\) fixed, the [four-tetrahedron phase calculation](shannon-erdos-page-spread-all-rational-resonances.md) reduces the spread-three density in the omission host to repeated knots. Here is the explicit evaluation, with no Bernoulli or polytope integral left. Put \(h=p-q\). Start at \(1/2\) and add the entry in the table:
\[
\begin{array}{c|c}
 D & \text{correction}\\ \hline
 0 & -1/(6pq) \\
 p,\ -q & +1/(6pq) \\
 h & -1/(12pq) \\
 p+q & -1/[12q(p+q)] \\
 -p-q & -1/[12p(p+q)] \\
 \text{all other }D & 0 .
\end{array}
\]
These are six distinct exceptional integers, with two producing the same excess. Both excesses are exactly the negative of the correction on the precise rational ray. Of the nonzero deficits, the sum-offset pair distinguishes which shore is the larger multiplier. In particular the maximum density at an unequal fixed rational aspect is \(1/2+1/(6pq)\), attained at the two named one-shore detunings. The exact square case \(p=q=1\) has coalescing knots and remains the [separate near-square table](gauss-erdos-omission-fixed-shore-difference-four-densities.md).

## Evaluation of the repeated knots

Use \(z=h-D\). For each \(a=-q,p\), the two knot lists are
\[
 (a,h/2,h,z),\qquad (a,h/2,z/2,z),
\]
with determinant weights \(1/2,1/4\), respectively (six times the tetrahedron volumes). For a double knot \(r\), its contribution to the spread-three density is its determinant weight times the inverse product of the two other knot differences, times \(1/6\) if \(r\) is integral or \(-1/12\) if \(r\) is half-integral. This is the periodic quadratic Fourier coefficient in the cited formula. All simple knots cancel between positive and negative frequencies. For \(p\ne q\) there are no triple knots.

* \(D=0\): the first lists have the double knot \(h\); together their pre-Bernoulli weights are \(1/(ph)-1/(qh)=-1/(pq)\). The second lists have the double knot \(h/2\), and their terms cancel since \(-q,p\) are symmetric about \(h/2\).
* \(D=p\): \(z=-q\) repeats in the two lists with \(a=-q\). Their weights are \(1/[p(p+q)]\) and \(1/[q(p+q)]\). Sum and use the integer factor. \(D=-q\) is the reflected calculation.
* \(D=h\): \(z=z/2=0\) repeats in both second lists. Their weights sum to \(1/(2ph)-1/(2qh)=-1/(2pq)\).
* \(D=p+q\): \(z/2=-q\) repeats only in the second list with \(a=-q\), giving weight \(-1/[2q(p+q)]\). For \(D=-p-q\), the repeated knot is \(p\), giving \(-1/[2p(p+q)]\).
* If \(D=h/2\) is an integer, the double knot \(h/2=z\) occurs in both lists for each \(a\). The factors involving their remaining non-\(a\) knot are \((h/2-h)=-h/2\) and \((h/2-z/2)=h/4\); the weights \(1/2,1/4\) therefore cancel exactly. No other candidate remains.

These limit statements are for the shared #600/#1033 omission host. They follow from the same phase-plane limit and the same two width-two bands; they do not classify unrestricted hosts.

## Independent polygon check

Fix the second shore phase \(y\) and the global phase \(t\), both uniform on the unit interval. Conditional on them, the first shore phase is one of the \(p\) roots \(x=(qy+Dt+j)/p\) in \([0,1)\), equally weighted. Clip the unit \((t,y)\)-square by \(0\le x\le1,\ x\ge t,\ y\ge t,\ x+y\ge1\). Summing the polygon areas computes the first band's mass by a method independent of the knot evaluation. This numerically agrees in 2,646 coprime unequal cases with \(p,q\le9,\ |D|\le24\) to maximum absolute error below \(7\times10^{-16}\).

~~~js
function density(p,q,d){let s=0;for(let j=-q-Math.max(d,0)-1;j<=p-Math.min(d,0)+1;j++){let P=[[0,0],[1,0],[1,1],[0,1]];for(const [A,B,C] of [[d,q,j],[-d,-q,p-j],[d-p,q,j],[-1,1,0],[d,q+p,j-p]]){let Q=[];for(let i=0;i<P.length;i++){const v=P[i],w=P[(i+1)%P.length],a=A*v[0]+B*v[1]+C,b=A*w[0]+B*w[1]+C;if(a>=0)Q.push(v);if(a*b<0){const t=a/(a-b);Q.push(v.map((x,k)=>x+t*(w[k]-x)));}}P=Q;}let area=0;for(let i=0;i<P.length;i++){const [x,y]=P[i],[xx,yy]=P[(i+1)%P.length];area+=x*yy-y*xx;}s+=area/(2*p);}return 1-2*s;}
function closed(p,q,d){
 if(d===0)return .5-1/(6*p*q);
 if(d===p||d===-q)return .5+1/(6*p*q);
 if(d===p-q)return .5-1/(12*p*q);
 if(d===p+q)return .5-1/(12*q*(p+q));
 if(d===-p-q)return .5-1/(12*p*(p+q));
 return .5;
}
const gcd=(p,q)=>q?gcd(q,p%q):p;
let n=0;
for(let p=1;p<=9;p++)for(let q=1;q<=9;q++)if(p!==q&&gcd(p,q)===1)
 for(let d=-24;d<=24;d++){
  if(Math.abs(density(p,q,d)-closed(p,q,d))>1e-12)throw Error([p,q,d]);
  n++;
 }
console.log(n);
~~~
