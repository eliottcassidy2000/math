# Precision with a growing clock-peeling budget

Use [Hadamard's marked precision model](https://github.com/eliottcassidy2000/math/commit/9e2cf697f380cb7242445cf59c5b0dd5a6906150). Two fixed reciprocal laws $U,V$ have denominators bounded by $D$ and coprime to all padding factors. For each fresh prime $p\le Y$ the Mersenne factor $2^p-1$ is independently active with probability $1/p$. A reader may drop some active factors, using the padding marks but not the original $U$ or $V$, then retain $b$ binary fractional places. Write $\Delta=d_{\rm TV}(U,V)$.

## Uniform erasure approximation

For **any** such padding-only (possibly randomized) removal policy, let $H_b$ be the event that no active prime greater than $b$ remains. Uniformly in $Y$ and in the policy, as $b\to\infty$,
$$d_{\rm TV}(\text{rounded residual reads})=\Delta\big(\Pr(H_b)+O(1/\log b)\big).$$
The implicit constant can depend on the fixed denominator bound. This controls the observation without revealing a padding tag.

To prove it use the finite quantization sandwich from Hadamard: the retained fraction lies between $\Pr(W'D\le2^{b/2})$ and $\Pr(W'\le2^b)$ for the residual integer product $W'$. The upper event requires no remaining active prime above $b+1$. For the lower event, if there is no remaining one above $b/4$, then $\log_2 W'\le Z=\sum_{p\le b/4}X_p\log_2(2^p-1)$, summing over *all* initial small active factors. Its mean is at most $\pi(b/4)\ll b/\log b$. With probability $1-O(1/\log b)$, $Z\le b/4$, which suffices for $b\ge4\log_2D$. The probability any initial active prime falls in $(b/4,b+1]$ is $O(1/\log b)$ by the same prime-count bound. This couples the upper and lower events to $H_b$ without any independence requirement between the removal policy and the padding.

## Marked versus random removal

Removing the $j$ largest is optimal up to the uniform error among all policies allowed $j$ removals: any policy fails $H_b$ if there are more than $j$ active primes above $b$, and the largest-first policy always succeeds on the complement. Put $\lambda=\sum_{b<p\le Y,\ p\text{ fresh}}1/p$. The best retained fraction is
$$\Pr(\mathrm{Poisson}(\lambda)\le j)+O(1/\log b).$$
The approximation of the actual independent Bernoulli count has total-variation error at most $\sum_{p>b}p^{-2}=O(1/b)$ by [Le Cam](https://msp.org/pjm/1960/10-4/pjm-v10-n4-p11-s.pdf). Thus if $b\to\infty$ and $\lambda\to\infty$, at $j=\lfloor\lambda+c\sqrt\lambda\rfloor$ the limit is $\Phi(c)$, with the Poisson normal approximation contributing $O(\lambda^{-1/2})$ for fixed $c$. For instance $b=(\log Y)^A$ for any fixed $A>0$ gives a growing transition, with $\lambda=\log\log Y-\log\log\log Y-\log A+o(1)$.

By contrast, if $b=Y^t$ with fixed $0<t<1$ and one removes $j$ uniformly chosen active primes, then $j/\log\log Y\to\theta\in[0,1]$ gives limiting fraction **$t^{1-\theta}$**. Conditional on a total of $K$ active factors and $h$ above $b$, the probability all $h$ are removed is $(\min(j,K))_h/(K)_h$ (falling factorial). Since $K/\log\log Y\to1$ in probability and $h$ converges to $\mathrm{Poisson}(-\log t)$, the expectation tends to $\mathbb E\theta^h=t^{1-\theta}$. Thus a fixed number of random removals has no asymptotic effect, whereas the same number targeted by the marks produces Hadamard's extra Poisson terms.


### Relative approximation for uniform random removal

[Euler's relative approximation](https://github.com/eliottcassidy2000/math/commit/fe422f2a802e98fe52282a24b5dd274e73117dd4) sharpens the largest-first case. There is also a multiplicative form for the uniform random policy itself:
$d_{\rm TV}(\text{rounded residual reads})=\Delta\,\Pr(H_b)\bigl(1+O(1/\log b)\bigr),$
uniformly in $Y,j$, including very rare survival. Fix the original high-prime indicators above a cutoff $u$. The conditional probability of $H_u$ decreases as one adds low active primes (the numerator of the falling-factorial ratio is bounded by $j$, while the denominator grows). Averaging over the independent high indicators retains coordinatewise monotonicity in the low indicators. Therefore, conditional on $H_u$, any increasing event on those low indicators has probability at most its unconditional probability. This elementary product-measure inequality follows by conditioning one coordinate at a time: the covariance of an increasing and a decreasing function is nonpositive.

Apply this at $u=b/4$ to the event $Z>b/4$. Separately, conditional on $H_b$, the probability of any initial factor in $(b/4,b]$ is still $O(1/\log b)$; if that interval is empty then $H_{b/4}$ and $H_b$ agree. At the upper threshold apply the same argument conditional on $H_{b+1}$ to the short interval above $b$. The three comparisons turn the additive finite sandwich into the relative statement. The proof is specific to this monotone removal policy, not a relative-error claim for arbitrary padding-dependent rules.

## The finite-bit endpoint

Keep $b$ fixed and peel the $j$ largest, with $j=\lfloor\mathbb E K+c\sqrt{\operatorname{Var}K}\rfloor$. Write $\Delta_b=d_{\rm TV}(\lfloor2^bU\rfloor,\lfloor2^bV\rfloor)$. The limit is **$\Phi(c)\Delta_b$**, not necessarily $\Phi(c)\Delta$. When $K\le j$, the output is the original $b$-bit observation. When the count of initial active primes above $b+1$ exceeds $j$, both outputs are zero. The exceptional probability goes to zero: these counts differ only by a bounded number of fixed small primes, and Bernoulli sums obey the central limit theorem with variance diverging. Equivalently one can use Berry–Esseen to give error $O_b(1/\sqrt{\log\log Y})$. The common zero atom cancels in the signed difference.

The literal replay below checks the finite sandwich for all 4,096 configurations of a small padding bank at 20 combinations of precision and peel count. For the 105/5607 control, even peeling *all* factors leaves total variation about 0.348485 at eight bits, rather than the unrounded $25/66\approx0.378788$.

```js
console.log((()=>{
 const g=(a,b)=>b?g(b,a%b):a;
 function law(M){let a=1n,k=0n;const h=new Map();do{a=a*2n%M;k++;const x=g(M,a-1n);h.set(x,(h.get(x)??0n)+1n);}while(a!==1n);return [h,k];}
 const [A,ka]=law(105n),[B,kb]=law(5607n);
 const primes=[5,7,13,17,19,23,29,31,37,41,43,47], n=primes.length;
 const Q=primes.reduce((a,p)=>a*BigInt(p),1n);
 function tv(b,j){
  const bins=new Map(),S=1n<<BigInt(b);let lo=0n,hi=0n;
  for(let i=0;i<1<<n;i++){
   const t=[],k=primes.reduce((a,p,z)=>{if(i>>z&1){t.push(p);return a;}return a*BigInt(p-1);},1n);
   const z=t.slice(0,Math.max(0,t.length-j));
   const W=z.reduce((a,p)=>a*((1n<<BigInt(p))-1n),1n);
   if(W*5607n<=(1n<<BigInt(b>>1)))lo+=k;if(W<=S)hi+=k;
   for(const [H,f] of [[A,kb],[B,-ka]])for(const [d,v] of H){const c=S/(d*W);bins.set(c,(bins.get(c)??0n)+k*f*v);}
  }
  const sum=Array.from(bins.values()).reduce((a,v)=>a+(v<0n?-v:v),0n);
  if(66n*sum<50n*ka*kb*lo||66n*sum>50n*ka*kb*hi)throw Error([b,j]);
  return Number(sum)/Number(2n*Q*ka*kb);
 }
 return [8,16,32,64].map(b=>[b,[0,1,2,4,12].map(j=>tv(b,j))]);
})());
```
