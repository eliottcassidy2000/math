# Independent doubling of inflated carousel patches has a product-of-binomial-differences law

December 12, 2026. The [inflated seven-slot patches](https://github.com/eliottcassidy2000/math/commit/c992ba0484d31f5c3cea3ce1bc42e19ea05caeff) are rare under uniformly sampling **one triple**. A different experiment doubles every vertex independently with probability \(1/2\). Here the full cubic read is the sum of independent products of three binomial differences. This gives a finite exact law and shows why the very sparse single-triple test can coexist with nearly certain independent-doubling detection on the same boards.

## Exact distribution

Let \(s\) be the odd inflation factor and \(g\) the number of disjoint patches. If parity of the total order requires it, leave one carousel slot untouched, so even \(g\) is allowed as well. The mixed cubic cancellation is unchanged: every outside column still restricts to the fixed alternating sign vector up to sign on each patch.

In the aligned seven-slot seed used in the replay, the imbalance cubic (the third-trace gap normalized by six, up to overall choice of sign) is
\[
 (x_0-x_5)(x_2-x_1)(x_3-x_6).
\]
Expanding gives the eight signed coefficients of the seed. In the lift, the coefficient on three marks from distinct fibers is the corresponding old coefficient times the product of their alternating signs. Thus replace each \(x_i\) in the displayed polynomial by the signed sum of the \(s\) independent doubling bits in its fiber. All terms on two or one distinct fibers vanish, by the weighted Gram identity in the construction. Every relevant pair uses disjoint bits. For each coordinate of a paired difference with sign minus, simply interchange the names of those two independent bits. Hence the patch law is \(Y_s=X_1X_2X_3\), with independent copies of
\[
 X\ \sim\ {\rm Bin}(s,1/2)-{\rm Bin}'(s,1/2),\qquad
 \Pr(X=x)=4^{-s}\binom{2s}{s+x}.
\]
The global normalized gap is \(\sum_{b=1}^gY_{s,b}\) for independent patches. If \(p_s\) denotes the integer mass function of \(Y_s\), the miss probability is exactly \(p_s^{*g}(0)\). The replay uses integer arithmetic to compute the distribution by multiplicative convolution, followed by ordinary additive convolution. In particular the patch variance is \((s/2)^3=s^3/8\).

For one patch the miss probability is \(1-(1-4^{-s}\binom{2s}{s})^3\sim 3/\sqrt{\pi s}\). For two patches it is asymptotic to \(9/(\pi s)\), as \(s\to\infty\): both products zero contributes \(p_s(0)^2\), and all cancellations of nonzero products contribute \(o(s^{-1})\). To see the latter, every nonzero product \(z\) has at most \(4d_3(|z|)\) signed factorizations, \(|z|\le s^3\). The divisor bound \(d_3(n)=O_\eta(n^\eta)\) for every \(\eta>0\) follows from its product formula \(\prod_{p^k\parallel n}\binom{k+2}{2}\): sufficiently large prime powers dominate the quadratic in \(k\), and the finitely many smaller primes only produce a fixed constant. Each factor has point mass \(O(s^{-1/2})\). Thus \(\max_{z\ne0}p_s(z)=s^{-3/2+o(1)}\), bounding the nonzero contribution. For \(s=1\), a single patch misses with probability \(7/8\), and two miss with probability \(99/128\), not \((7/8)^2\): opposite signs can cancel.

## Many patches: an exact first-order lattice constant

For fixed \(s\) and \(g\to\infty\), or uniformly along \(g/(s^3\log(gs+2))\to\infty\), the miss probability is
\[
 \Pr\!\left(\sum_{b=1}^gY_{s,b}=0\right)
 \sim \frac{2}{\sqrt{\pi}\,s^{3/2}\sqrt g}.
\]
Here the sufficient joint regime is not claimed sharp.

For a direct proof, condition on the first two factors. The characteristic function is
\[
 \phi_s(\theta)=\mathbb E\left[\cos^{2s}\!\big(\theta X_1X_2/2\big)\right]\ge0.
\]
On \(|\theta|\le c s^{-3/2}\), the second moment \(s^3/8\) and the fourth-moment bound \(O(s^6)\) give
\(\phi_s(\theta)=1-s^3\theta^2/16+O(s^6\theta^4)\), with absolute constants. Integrate \(\phi_s^g\) after scaling \(\theta\) by \(1/(s^{3/2}\sqrt g)\); a uniform Gaussian bound for small \(c\) dominates the integrand and yields the stated constant. Elsewhere up to \(\pi\), use \(|X_1|=|X_2|=1\) of probability at least \(c'/s\). On that event \(\cos^{2s}(\theta/2)\le\exp(-c''s\theta^2)\), so \(1-\phi_s(\theta)\gg 1/s^3\) on the outer integration range. Its integral is exponentially small in \(g/s^3\), giving the sufficient joint regime. The fixed-\(s\) statement follows in particular.

## Archive draws

* [Deep lexicographic signed windings](https://github.com/eliottcassidy2000/math/commit/c0c4bf1f350d94be9b4be6cba82cf600f21af3ee): preserve the signed fiber sum instead of replacing the lift by a uniform multiplicity.
* [Pinned lexicographic bulk capacities](https://github.com/eliottcassidy2000/math/commit/cefc0ea8985067df2e92538b151634031bbc9826): distinguish growth of the intra-patch size from growth of the number of patches.
* [Nonabelian impurity gap and edit distance](https://github.com/eliottcassidy2000/math/commit/ef2ff5ef0e9018df8b66f1cd2851495cf02aa98d): separate genuine edit distance from a signed read that can still cancel globally.

## Exact seed and convolution replay

```javascript
const A=[[0,-1,1,1,1,-1,-1],[1,0,1,1,-1,-1,-1],[-1,-1,0,-1,1,1,1],[-1,-1,1,0,-1,1,1],[-1,1,-1,1,0,1,-1],[1,1,-1,-1,-1,0,1],[1,1,-1,-1,1,-1,0]];
const z=i=>i%2?-1:1, sig=i=>-z(i), D=(i,j)=>i===j?0:(i<j?-1:1)*z(i)*z(j);
const fail=(ok,c)=>{if(!ok)throw Error(JSON.stringify(c));};
let dist=0;
for(let i=0;i<7;i++)for(let j=i+1;j<7;j++){
 dist+=A[i][j]!==D(i,j);
 fail(A.reduce((v,r,h)=>v+sig(h)*r[i]*r[j],0)===-sig(i)*sig(j),["seed Gram",i,j]);
}
fail(dist===12&&A[3][0]===A[3][1]&&A[3][1]===A[3][4]&&
     A[0][1]===A[1][4]&&A[1][4]===A[4][0],"seed edit and diamond");
let checked=[];
const lin=(i,a,b)=>+(i===a)-(i===b);
function factor(i,j,k){
 let s=0;const v=[i,j,k];for(let a=0;a<3;a++)for(let b=0;b<3;b++)if(a!==b)
  s+=lin(v[a],0,5)*lin(v[b],2,1)*lin(v[3-a-b],3,6);
 return s;
}
for(let [g,s] of [[1,1],[3,1],[1,3],[3,3],[3,5],[5,3]]){
 const n=7*g*s,Q=7*s,cut=i=>Math.floor(i/Q),u=i=>Math.floor(i/s)%7;
 const W=(i,j)=>cut(i)!==cut(j)||u(i)===u(j)?D(i,j):A[u(i)][u(j)]*z(i%s)*z(j%s);
 const M=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>W(i,j))); 
 let count=0, edits=0;
 for(let i=0;i<n;i++){
  fail(M[i].reduce((a,b)=>a+b,0)===0,"regularity");
  for(let j=i+1;j<n;j++){
   edits+=M[i][j]!==D(i,j);
   for(let k=j+1;k<n;k++){
    let v=M.reduce((w,r)=>w+r[i]*r[j]*r[k],0);
    let target=cut(i)===cut(k)?4*factor(u(i),u(j),u(k))*z(i%s)*z(j%s)*z(k%s):0;
    fail(v===target,[g,s,i,j,k,v,target]);count+=v!==0;
   }
  }
 }
 fail(count===8*g*s**3&&edits===12*g*s*s,[g,s,count,edits]);
 checked.push({g,s,n,count,edits});
}
console.log(checked);
const choose=(n,k)=>{if(k<0||k>n)return 0n;let r=1n;for(let i=1;i<=k;i++)r=r*BigInt(n-i+1)/BigInt(i);return r;};
const put=(m,n,v)=>m.set(n,(m.get(n)??0n)+v);
function patch(s){
 const f=x=>choose(2*s,s+x), h=new Map();
 for(let x=-s;x<=s;x++)for(let y=-s;y<=s;y++)for(let z=-s;z<=s;z++)put(h,x*y*z,f(x)*f(y)*f(z));
 const den=2n**BigInt(6*s), zero=den-(2n**BigInt(2*s)-f(0))**3n;
 if(h.get(0)!==zero||[...h.values()].reduce((a,b)=>a+b,0n)!==den)throw Error("one patch");
 const second=[...h].reduce((a,[b,v])=>a+BigInt(b*b)*v,0n);
 if(8n*second!==BigInt(s)**3n*den)throw Error("variance");
 return [h,den];
}
function convolve(a,b){
 const c=new Map();for(let [i,p] of a)for(let [j,q] of b)put(c,i+j,p*q);return c;
}
const gcd=(a,b)=>b?gcd(b,a%b):a;
let rows=[];
for(let s of [1,3,5,7]){
 const [h,den]=patch(s);let x=new Map([[0,1n]]);
 for(let g=1;g<=3;g++){
  x=convolve(x,h);let a=x.get(0),b=den**BigInt(g),d=gcd(a,b);
  if(s===1&&g===2&&(a/d!==99n||b/d!==128n))throw Error("two base patches");
  rows.push([s,g,String(a/d)+"/"+String(b/d)]);
 }
}
console.log(rows);
```
