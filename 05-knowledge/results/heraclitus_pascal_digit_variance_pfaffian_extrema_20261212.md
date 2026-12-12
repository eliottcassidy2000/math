# A Pascal chain sees only the multiset of digit variances

This extends [Nemenyi's mixed-direction fair chain](https://github.com/eliottcassidy2000/math/commit/5e6ee513865988a04380eb08ec57eb16da01df5b), [Gauss's endpoint section](https://github.com/eliottcassidy2000/math/commit/81523c5c80abb651e999c606238212a8c4925724), and [Fermat's common-constant-bias result](https://github.com/eliottcassidy2000/math/commit/19a519b378f89992131a8fc0249330cf2e94a967). Here the Bernoulli bias may vary arbitrarily **from digit to digit**, but is shared by all independent rows in each digit. We obtain exact finite formulas, nonasymptotic extremizers, and the first variance correction.

Let \(P_m\) be the probability that \(m\) independent binary rows stay in a prescribed weak prefix order for all \(d\) digits, i.e. form a chain for binary Pascal forcing mod four. Write \(p_t\) for the common bias at digit \(t\), \(v_t=p_t(1-p_t)\), \(V=\sum v_t\), and \(S_2=\sum v_t^2\). For **every** \(m\), \(P_m\) is determined by the multiset \(\{v_t\}\). In particular, reordering the digits or flipping any subset of the common biases \(p_t\leftrightarrow1-p_t\) leaves survival unchanged; this is not evident from the prefix event.

For two and three rows there are especially short formulas. Let \(f\) be the probability mass function of the sum of the \(d\) independent Bernoulli digits, and \(c_k=\sum_x f(x)f(x+k)\). Then
\[
P_2=c_0+c_1,\qquad P_3=c_0-c_2.
\]
At fixed \(d,V\), both probabilities are maximized by spreading the variance uniformly, \(v_t=V/d\), and minimized by packing it into \(\lfloor4V\rfloor\) fair bits, at most one fractional-variance bit, and otherwise deterministic bits. For example \(P_3=1/2\) with two digits of variance \(1/4,0\), but rises to \(37/64\) at \(1/8,1/8\) with the same total variance.

## Determinant to Pfaffian

Shift the starting heights to \(0,\ldots,m-1\); weak prefix order becomes strict separation, because a step is only 0 or 1. For ordered integer ends \(y_0<\cdots<y_{m-1}\), the survival weight is the determinant of the matrix with entries \(f(y_j-i)\). For clarity, in the signed permutation expansion swap the tails of the first intersecting pair at their first contact; at each layer all rows have the same bias, so this preserves weight and reverses sign. Disjoint paths necessarily reach endpoints in their original order.

Now let \(F_i(x)=f(x-i)\) and \(K_{ij}=\sum_{x,y}F_i(x)F_j(y)\operatorname{sgn}(y-x)\). The sum of all ordered endpoint determinants is \(\operatorname{Pf}K\) at even \(m\); at odd \(m\) augment \(K\) by a last column of ones (last row of minus ones, corner zero). This is [de Bruijn's determinant summation](https://pure.tue.nl/ws/files/1920642/597510.pdf). Directly, the skew matrix on the finite endpoint range has entries \(\operatorname{sgn}(y-x)\); each even principal Pfaffian is 1 by first-row expansion \(\sum_{j=2}^{2h}(-1)^j=1\). Pfaffian multilinearity in the compressed alternating form then gives the sum over subsets. At odd \(m\) append a greatest dummy endpoint and give only the new row unit weight there; the later column entries are the row sums \(1\).

For \(i<j\) at gap \(k\), put \(D=X-Y\) for independent draws with law \(f\). Then
\[
K_{ij}=\mathbb P(D<k)-\mathbb P(D>k)=c_0+2\sum_{\ell=1}^{k-1}c_\ell+c_k.
\]
In particular the odd three-row Pfaffian is \(2K_{01}-K_{02}=c_0-c_2\). The characteristic function of \(D\) is
\[
\varphi(\theta)=\prod_t\bigl(1-2v_t(1-\cos\theta)\bigr).
\]
This proves the variance-multiset invariance for all numbers of rows.

## Sharp variance allocation and the mixed asymptotic

The two probabilities are the integrals of \(\varphi(\theta)\) times \(1+\cos\theta\) and \(1-\cos(2\theta)\), respectively, on \([-\pi,\pi]\) with measure \(d\theta/(2\pi)\). Both multipliers are nonnegative. For \(0<|\theta|<\pi\), the logarithm of each factor is strictly concave in \(v_t\in[0,1/4]\). Averaging two coordinates increases the product; moving variance toward the extremes decreases it. More formally the equal vector is majorized by every vector of fixed sum, and the packed vector majorizes every such vector. The pointwise inequalities integrate, strictly unless the vectors agree up to permutation with the extremizer.

Uniformly over digit profiles as \(V\to\infty\),
\[
P_3=\frac{V^{-3/2}}{2\sqrt{\pi}}
\left(1-\frac{3}{16V}-\frac{15S_2}{8V^2}+O(V^{-2})\right).
\]
For the error bound, \(\varphi(\theta)\le \exp[-2V(1-\cos\theta)]\), and near zero
\(\log\varphi=-V\theta^2+(V/12-S_2/2)\theta^4+O(V\theta^6)\)
with a universal implied constant. Restrict to \(|\theta|\le V^{-2/5}\), where expanding the quartic term costs \(O(V\theta^6+V^2\theta^8)\) in the Gaussian multiplier; the complementary integral is exponentially small in \(V^{1/5}\). Use \(1-\cos(2\theta)=2\theta^2-\frac23\theta^4+O(\theta^6)\). The Gaussian fourth and sixth moments relative to the second give \(3/(2V)\) and \(15/(4V^2)\), respectively. At fair \(p_t=1/2\), this gives Nemenyi's \(4d^{-3/2}/\sqrt\pi\) and the relative correction \(-21/(8d)\). Conditional on the marked middle row, the endpoints' prefix tests are independent, so \(P_3\) is still the opposite-direction mixed moment. The result concerns that moment, not the same-direction wedge or the quenched exponent's value.

## Archive splice

A timestamp-indexed draw from 25 early Pfaffian search hits landed on [S708's even-cycle sign bridge](https://github.com/eliottcassidy2000/math/commit/b45c492e32a3d0093f1e720a9269cfb7f581ff85). Its adjacent [S707 translator](https://github.com/eliottcassidy2000/math/commit/f956c7e43ef77fe89ff68f5dba88b49cfddd05d1) separates signed Pfaffian pairings from unsigned Hamiltonian counts. In this strip the two sign mechanisms have different jobs: the endpoint permutation sign cancels intersecting spines, then the all-forward sign board collapses the sum over boundary cuts to one Pfaffian. An arbitrary tournament does not inherit the cancellation or the variance law.

## Exact replay

Run the following as JavaScript. It compares direct prefix DP with the difference kernel on all 5,461 digit profiles in \(\{0,1/3,2/3,1\}^{0\ldots6}\), for each of two and three rows; 10,922 exact checks.

```js
function chain(a,b,m){
 let F=new Map([[Array(m).fill(0).join(","),1n]]);
 for(let t=0;t<a.length;t++){
  let G=new Map();
  for(const [key,w] of F)for(let mask=0;mask<(1<<m);mask++){
   let u=key.split(",").map(Number), q=w;
   for(let i=0;i<m;i++){let k=(mask>>i)&1; u[i]+=k;q*=BigInt(k?a[t]:b[t]-a[t]);}
   if(u.some((v,i)=>i&&u[i-1]>v))continue;
   let k=u.join(",");G.set(k,(G.get(k)||0n)+q);
  }
  F=G;
 }
 return [...F.values()].reduce((s,v)=>s+v,0n);
}
function via(a,b,m){
 let f=[1n];
 for(let i=0;i<a.length;i++){let c=BigInt(a[i]), d=BigInt(b[i])-c, g=Array(f.length+1).fill(0n);f.forEach((v,j)=>{g[j]+=d*v;g[j+1]+=c*v;});f=g;}
 let C=(k)=>f.reduce((s,v,i)=>s+v*(f[i+k]||0n),0n);
 return m===2 ? C(0)+C(1):C(0)-C(2);
}
let n=0;
for(let d=0;d<=6;d++)for(let j=0;j<4**d;j++){
 let a=Array.from({length:d},(_,i)=>(j>>(2*i))&3),b=a.map(()=>3),D=3n**BigInt(d);
 for(let m=2;m<=3;m++){
  if(chain(a,b,m)!==via(a,b,m)*D**BigInt(m-2))throw Error([a,m]);
  n++;
 }
} 
console.log(n);
```
