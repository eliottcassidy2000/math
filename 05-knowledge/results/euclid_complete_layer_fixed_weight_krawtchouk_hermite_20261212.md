# Fixed-size parity probes prefer a square-root imbalance

In the complete-layer parity read, a witness activates an odd number of ports in every layer. Independent activation and activation conditioned on an exact total are different design problems. For two layers of widths $a,n-a$ and exactly $k$ active ports uniformly sampled, success for even $k$ is just “the first layer gets an odd number.” Thus maximize
$$\frac12\left(1-\frac{K_k(a;n)}{\binom nk}\right),\qquad
K_k(a;n)=[z^k](1-z)^a(1+z)^{n-a}.$$
Here $K_k$ is the binary Krawtchouk polynomial; the formula is just the signed hypergeometric count.

## Exact four-port optimum

Put $d=n-2a$. Then
$$24K_4=d^4-(6n-8)d^2+3n(n-2).$$
The optimum is exactly the permitted squared imbalance $d^2$ nearest to $3n-4$, including tied choices. This explains the six-port example: $d^2=16$ for widths $(1,5)$ beats $d^2=0$ for widths $(3,3)$. It is not an artefact of such a small board: the optimal gap is $\sqrt{3n}+O(1)$.

## Fixed even sample size

For fixed even $k$, let $\xi$ be the largest nonnegative zero of the probabilists' Hermite polynomial $\operatorname{He}_{k-1}$ (zero for $k=2$). Then every optimum has
$$|n-2a|=\xi\sqrt n+O_k(1),\qquad
\Pr(\mathrm{success})=\frac12-\frac{\operatorname{He}_k(\xi)}{2n^{k/2}}+O_k(n^{-k/2-1}).$$
In particular the optimum is not asymptotically exactly balanced on the square-root scale for any even $k\ge4$.

To prove it set $x=d/\sqrt n$ and $P_j(x)=j!n^{-j/2}K_j$. Differentiating the coefficient-generating polynomial gives the recurrence
$$P_{j+1}=xP_j-j(1-(j-1)/n)P_{j-1}.$$
So $P_k$ tends coefficientwise to $\operatorname{He}_k$ with $O_k(n^{-1})$ errors, including its derivatives on compact sets. The monic leading terms bound minimizers to a fixed compact interval. The positive absolute values of successive Hermite extrema increase outward: by the Hermite ODE, the derivative of
$$\operatorname{He}_k(x)^2+\operatorname{He}'_k(x)^2/k$$
is $2x\operatorname{He}'_k(x)^2/k$, positive in integrated form on every nontrivial interval on the positive axis. The rightmost critical point is a strict local minimum (the zeros are simple and real), so it is the unique global minimum on the positive side. The odd derivative is simple there; for large $n$ the closest continuous minimum moves by only $O_k(n^{-1})$. A discrete minimum is at one of the two bracketing grid sites of step $2/\sqrt n$, because the polynomial is strictly monotone on either side locally. This gives the $O(1)$ error in imbalance and an $O(n^{-1})$ error in the scaled minimum value. Finally $k!\binom nk=n^k(1+O_k(n^{-1}))$.

## More layers: a contrasting return to balance

For $r$ layers and exactly $r+2$ active ports, the exact count of successful subsets is
$$\frac{\prod_i a_i}{6}\sum_i(a_i-1)(a_i-2).$$
One layer receives three activations and all others receive one. For $r\ge3$, nearly equal widths are the only optimal width multiset once $n\ge16r^2$. To see this, take widths $a\ge b+2$ and let $C$ be the sum of $(a_i-1)(a_i-2)$ outside this pair. Smoothing $(a,b)$ to $(a-1,b+1)$ improves the count precisely when
$$C+(a-b-1)^2-3(a+b)+5>0,$$
by factoring the common product of the other widths and viewing the objective as a quadratic in $ab$. At a maximum the largest and smallest widths therefore differ by at most $1+\sqrt{3n}$. Under the displayed threshold every width is then at least $2\sqrt n$. One other layer contributes at least $3n$ to $C$, contradicting the failure of smoothing. This threshold is sufficient, not asserted sharp.

For the standard Hermite recurrence, differential equation and real-zero properties see the [NIST DLMF classical orthogonal polynomials chapter](https://dlmf.nist.gov/18). The generating-function scaling argument here does not assume a distributional approximation of the draws.

The replay checks every quartic argmin at 16,107 widths up to $n=180$, and compares exact binomial sums for higher fixed sample sizes. At $n=10,000$, the optimal gaps for $k=4,6,8,10$ are $174,286,374,452$ respectively.

```js
console.log((()=>{
 const B=(n,k)=>{if(k<0||k>n)return 0n;let b=1n;for(let j=1;j<=k;j++)b=b*BigInt(n-j+1)/BigInt(j);return b;};
 function K(n,a,k){let q=0n;for(let j=0;j<=k;j++)q+=BigInt(j%2?-1:1)*B(a,j)*B(n-a,k-j);return q;}
 let cases=0,samples=[];
 for(let n=4;n<=180;n++){let best=null,approx=Infinity;for(let a=1;a<n;a++){
  const z=n-2*a,x=z*z, target=3*n-4, dist=(x-target)**2;
  const k=K(n,a,4);
  if(24n*k!==BigInt(z**4-(6*n-8)*z*z+3*n*(n-2)))throw Error("quartic");
  best=best===null||k<best?k:best;approx=Math.min(approx,dist);cases++;
 }for(let a=1;a<n;a++){
  const z=n-2*a;if((K(n,a,4)===best)!==(((z*z-(3*n-4))**2)===approx))throw Error("argmin");
 }}
 for(const n of [100,1000,10000])for(const k of [4,6,8,10]){
  let best=null,z0=0;
  for(let a=1;2*a<=n;a++){const x=K(n,a,k);if(best===null||x<best){best=x;z0=n-2*a;}}
  samples.push([n,k,z0,z0/Math.sqrt(n)]);
 }
 const unbalanced=[];
 for(let r=3;r<=8;r++){let last;for(let n=r;n<=Math.min(90,16*r*r);n++){
  const base=Array.from({length:r},(_,i)=>Math.floor(n/r)+(i<n%r?1:0));
  const weight=A=>A.reduce((q,a)=>q*BigInt(a),1n)*BigInt(A.reduce((q,a)=>q+(a-1)*(a-2),0));
  const t=weight(base);let high=false;
  function walk(A,left,m){if(high)return;if(A.length===r){if(left===0&&weight(A)>t)high=true;return;}let slots=r-A.length;for(let j=m;j*slots<=left;j++){if(slots===1&&j!==left)continue;A.push(j);walk(A,left-j,j);A.pop();}}
  walk([],n,1);if(high)last=n;
 }unbalanced.push([r,last]);}
 return {cases,samples,unbalanced};
})());
```
