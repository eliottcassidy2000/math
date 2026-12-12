# Uniform run-length free-star survival, not a double limit

In the [killed free-star kernel](https://github.com/eliottcassidy2000/math/commit/5417e6d0feaf93e1a960bf83fd0cd1ba7361f9b6), start uniformly from unrestricted cores over fixed F_q of even characteristic. Write m=floor(n/2), S_(n,k) for survival through k further stars, and L_k for the infinite product of binary-presence transfers. Then
```
| log S_(n,k) - log L_k | <= C_q / ((m+1) log(m+2))
```
**uniformly for every run length k** (enlarge C_q to cover small starting orders). The same cutoff gives an O_q(1/((m+1)log(m+2))) total variation coupling for the whole retained space-time prime portrait under survival. The estimate uses the fact that the polynomial degree continues to grow: the local CRT error is summable in time.

In particular the asymptotic survival rate per star is the infinite Perron product, approximately 0.777215006 in binary, even at fixed starting order. One need not take starting order to infinity before the run length.

## Exact path weight and an adaptive CRT

By the killed kernel S_(n,k) is the expectation over independent uniform monic polynomials P_0,...,P_k of degrees m_i=floor((n+i)/2) of
```
W = product_(i<k) product_p (1-a_p)^[p divides both P_i and P_(i+1)],
a_p=q^(-deg p).
```
For edge i retain only irreducibles of degree <=D_i, where D_i is nondecreasing and chosen so that the product of all retained primes has degree <=m_i, with q^D_i comparable to m_i for m_i large. For example use the bound sum_(d<=D) d*pi_q(d) <= q^(D+1)/(q-1) and take its largest allowable D (degree zero is always allowed). A vertex i of the time path needs residues for edges i-1 and i, so exactly this increasing cutoff ensures its total residue product fits its own degree. CRT makes all retained prime-presence bits independent across primes and times, with means a_p. Thus the truncated weight W_low and its whole tilted retained portrait are **identical** in the finite polynomial and independent Bernoulli models.

## Tail comparison after conditioning on survival of the small primes

Let Q_low be the probability tilted by W_low in either model. Fix every polynomial except two adjacent ones. The factors of W_low that then vary lie on at most their three adjacent time edges, are all at most one, and have a normalizing expectation bounded below by a positive constant depending only on q. Indeed Jensen gives a lower bound on its logarithm by
```
sum_p (2 a_p + a_p^2) log(1-a_p),
```
which converges. On the outer edges one membership is fixed and the other has mean at most a_p; on the middle edge both are independent before tilting. The argument works identically for the Bernoulli model. Consequently under Q_low the probability that an omitted p divides both trial positions is <=C_q a_p^2, even if its degree is too large for the retained CRT.

Write V=W/W_low, the omitted product. Then E_(Q_low)(-log V) and E_(Q_low)(1-V) are both at most a constant times
```
sum_(i<k) sum_(deg p>D_i) a_p^3
 <= C_q sum_(i<k) q^(-2D_i)/(D_i+1)
 <= C'_q / ((m+1)log(m+2)).
```
The first inequality uses -log(1-a)<=2a. The next uses pi_q(d)<=q^d/d, and the last sums the bound using m_i growing as m+i/2. Jensen also gives log E_(Q_low)V >= E_(Q_low) log V, proving the two-sided logarithmic comparison with the common truncated expectation. For total variation, the full tilted law is Q_low further tilted by 0<V<=1, so its distance is at most E_(Q_low)(1-V). Project to the retained portrait and compare the two models through their common truncated portrait.

## From the approximation to the single survival rate

For a_p=a, write rho(a)>0 and lambda(a)<0 for the eigenvalues of the binary-presence matrix, and let g_k be its one-prime survival. Since g_0=1 and g_1=1-a^3,
```
g_k = A(a) rho(a)^k + [1-A(a)] lambda(a)^k,
A(a)=(1-a^3-lambda(a))/(rho(a)-lambda(a)).
```
Row sums give rho>=1-a^2, and |lambda|/rho<=4/9 for a<=1/2. Also A=1+O(a^2), bounded away from zero, so the products of A and rho converge absolutely. Thus L_k=C*r^k*(1+O_q((4/9)^k)), with r=product_p rho(a_p); the uniform log bound gives the same kth-root rate for S_(n,k) at any initial order. If the starting unrestricted core has a particular polynomial rather than a uniform one, its first successful step gives a next-polynomial density bounded above and below by positive constants (depending on that starting polynomial), so the kth-root rate is unchanged as well. No Markov assertion is made after the first failure.

## Small finite control

The code evaluates the binary finite kernel directly and compares to the Bernoulli transfer product truncated at prime degree 14; the analytic bound above is independent of these examples.

```js
const deg=p=>31-Math.clz32(p);
function rem(p,f){while(p&&deg(p)>=deg(f))p^=f<<(deg(p)-deg(f));return p;}
function irreducibles(n){
 const L=[];
 for(let p=2;p<1<<(n+1);p++){
  if(deg(p)>n)break;
  if(!L.some(f=>2*deg(f)<=deg(p)&&rem(p,f)===0))L.push(p);
 }
 return L;
}

function finite(m,k){
 let d=m, cur=new Float64Array(1<<d).fill(1/(1<<d));
 let mNext=m+Math.ceil(k/2), P=irreducibles(mNext), cache=[];
 for(let e=m;e<=mNext;e++){
  cache[e]=Array.from({length:1<<e},(_,j)=>P.reduce((b,p,i)=>rem((1<<e)+j,p)===0?b|1n<<BigInt(i):b,0n));
 }
 const pWeight=new Map(P.map((p,i)=>[1n<<BigInt(i),1-2**(-deg(p))])), lookup=new Map([[0n,1]]);
 function weight(b){if(lookup.has(b))return lookup.get(b);const z=b&-b,x=pWeight.get(z)*weight(b^z);lookup.set(b,x);return x;}
 for(let j=1;j<=k;j++){
  const e=m+(j>>1), next=new Float64Array(1<<e);
  for(let i=0;i<cur.length;i++)for(let h=0;h<next.length;h++)next[h]+=cur[i]*weight(cache[d][i]&cache[e][h])/next.length;
  d=e;cur=next;
 }
 return cur.reduce((s,x)=>s+x,0);
}
function infinite(k){
 const P=irreducibles(14), counts=[];
 for(const p of P)counts[deg(p)]=(counts[deg(p)]||0)+1;
 let L=1,r=1;
 for(let d=1;d<counts.length;d++){
  const a=2**(-d);let x=1-a,y=a;
  for(let j=0;j<k;j++)[x,y]=[(x+y)*(1-a),(x+y*(1-a))*a];
  L*=(x+y)**counts[d];r*=(1-2*a**3/(1+a*a+Math.sqrt((1+a*a)**2-4*a**3)))**counts[d];
 }
 return {L,r};
}
for(const k of [1,2,4,8]){
 const inf=infinite(k);
 console.log({k,m2:finite(2,k),m4:finite(4,k),...inf});
}
```
