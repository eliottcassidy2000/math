# The exact common-factor law for adjacent nested graph spectra

Let every edge of a growing labeled complete graph have an independent uniform color in F_q, q a power of two. At order n=2m+epsilon, use half-characteristic polynomial h, so the characteristic polynomial is t^epsilon h². Let h' be the next half-polynomial, of degree m+epsilon. We consider *the actual nested pair*, not independently sampled graphs and not an iterated Markov approximation. From order one the current polynomial is 1 so the gcd is trivially 1; below assume m≥1.

Write P_j(Q)=product_(i=1..j)(1-Q^(-i)), s=m−1+epsilon, and

    C(G) = product_{f irreducible} P_(v_f(G))(q^(2deg f)).

There is an exact, two-stage sampler for (h,h') at every n:

1. Choose a monic polynomial G of degree at most s, with probability P_s(q²) q^(-3 deg G)/C(G).
2. Given G, draw independent uniform monic U,V of degrees m−deg G and m+epsilon−deg G. Then (h,h')=(G U,G V).

Here G is not an arbitrary artificial mixture variable: it has the law of the vertex-deletion forced divisor of the original parent. In the even-to-odd step h,h' have the same degree, and their joint law is **exactly exchangeable**. This does not imply the whole growing spectral process is Markov; see the [three-vertex history obstruction](https://github.com/eliottcassidy2000/math/commit/eb6b8dbd9a7a27e69a8d522ec88df03de94fadd9) and [Euclid's obstruction after adding the one-step mark](https://github.com/eliottcassidy2000/math/commit/6abd2c2099e7216b17d00325d15fa66535d82e23).

## Why the adjacent pair factors exactly

Multiply the [all-field law of the current spectrum](https://github.com/eliottcassidy2000/math/commit/55f38c5ad091dd6af6e061f444869cd4aabf598b) by its [conditional marked-divisor law](https://github.com/eliottcassidy2000/math/commit/eb6b8dbd9a7a27e69a8d522ec88df03de94fadd9). At each prime of degree d with current exponent r and forced-divisor exponent k, the factor P_r(q^(2d)) cancels. The product of the resulting local weights is q^(-2 deg G)/C(G) exactly when G divides h. The even-order restriction G != h simply means deg G≤m−1; it replaces P_m(q²) by P_(m−1)(q²) in the numerator, since the removed mark mass is q^(-2m). Thus each pair (h,G) satisfying the degree and divisibility conditions has probability

    q^(-m) P_s(q²) q^(-2 deg G)/C(G).

There are q^(m−deg G) possibilities for h/G, all with the same mass. Conditional on the original graph, h'/G is uniform for every parent with that divisor, so it stays uniform independently of U after averaging. In particular each joint spectral probability equals

    q^(-2m-epsilon) P_s(q²)
       sum_{G | gcd(h,h'), deg G<=s} q^(-deg G)/C(G).

## Nested common factors

For independent uniform monic polynomials of degrees a≤b, their gcd has degree j<a with probability (1−1/q)q^(-j), and has degree a with probability q^(-a). Conditional on the degree it is uniform. One quick proof: the generating relation for all ordered pairs at degrees a,b, grouped by their monic gcd, recursively gives coprime probability 1−1/q for a,b≥1, and probability one when one degree is zero.

Consequently gcd(h,h')=G times that ordinary uniform gcd at degrees m−deg G and m+epsilon−deg G. In particular

    Pr(gcd(h,h')=1) = (1−1/q) P_s(q²).

Over F₂ this tends to **0.34426876856**, in contrast with [Kaczynski's 0.387596 for independent graph polynomials](https://github.com/eliottcassidy2000/math/commit/5792acff67a639ad956adc036257d807b6f15b57) and 0.5 for independent uniform monic polynomials. Here even and odd have the same limit but different finite factors. The full finite degree law can be written without enumerating factors: for k<m,

    Pr(deg gcd=k)=(1−1/q) q^(-k) P_s(q²) sum_(0<=d<=min(s,k)) q^(-d)/P_d(q²),

and for k=m replace 1−1/q by 1 and sum through s. Indeed the marginal mass of deg G=d is P_s(q²) q^(-2d)/P_d(q²), from the geometric-degree product for G.

## Limiting polynomial and the other Euler factors

The unconditioned correction G_infty is the product of independent uniform monic factors of geometric degrees with rates q^(-2j), j≥1 (the rate R means mass (1−R)R^k at k). The finite G is this product conditioned on its degree being at most s, by the [geometric sampler](https://github.com/eliottcassidy2000/math/commit/55f38c5ad091dd6af6e061f444869cd4aabf598b). The limiting nested gcd is G_infty times an independent uniform monic polynomial whose degree is geometric of rate q^(-1).

This convergence holds on polynomial identities, in total variation O_q(q^(-m)). The discarded mass for G is 1−P_infty(q²)/P_s(q²)=O_q(q^(-2m)). Given G, couple the remaining gcd degree to the geometric one by clipping at m−deg G, matching uniform polynomials whenever the degrees agree. The expected error is at most q^(-m) times a bounded moment E q^deg(G_infty), since q times the largest geometric rate is q^(-1).

At a closed point of degree d, the limiting gcd exponent is the sum of independent geometric counts of rates q^(-2d), q^(-3d), q^(-5d), q^(-7d), ...; these packets are independent across points. Each factor of geometric degree with uniform monic choice yields independent closed-point valuations by unique factorization, including the ordinary gcd degree factor. Also the limiting degree-h mass is asymptotic to

    (1−1/q) P_infty(q²) / product_(j>=1)(1−q^(1−2j)) · q^(-h),

by convolution with the ordinary geometric degree; for q=2 the constant is 0.8208162803. This is a finite-field nested spectral result, not a claim about absolute-shtuka descent.

## Replay

All 33,864 binary labeled extensions from orders 2 through 5 give the predicted probabilities for 60 feasible or candidate spectral pairs, tested by exact integer cross-multiplication. The finite coprimality ratios are 1/2, 3/8, 3/8, 45/128.

```js
function h(n,e,mask=(1<<n)-1){if(!mask)return 1;
 const b=mask&-mask,i=31-Math.clz32(b),r=mask^b;
 let z=h(n,e,r)<<(+(pop(mask)%2===0));
 for(let s=r;s;s&=s-1){const c=s&-s,j=31-Math.clz32(c);if(e[i]>>j&1)z^=h(n,e,r^c)}
 return z
}
const pop=x=>{let k=0;for(;x;x&=x-1)k++;return k};
function graph(n,z){
 let e=Array(n).fill(0),k=0;for(let j=1;j<n;j++)for(let i=0;i<j;i++,k++)if(z>>k&1){e[i]|=1<<j;e[j]|=1<<i}return e
}
function grow(e,u){return e.map((x,i)=>x|((u>>i&1)<<e.length)).concat(u)}
function rank(v){const p=[];let r=0;for(let x of v){while(x){let j=31-Math.clz32(x);if(p[j])x^=p[j];else{p[j]=x;r++;break}}}return r}
function mod(a,b){for(let d;(d=Math.clz32(b)-Math.clz32(a))>=0&&a;)a^=b<<d;return a}
function gcd(a,b){while(b)[a,b]=[b,mod(a,b)];return a}
function divide(a,b){let q=0;for(let d;(d=Math.clz32(b)-Math.clz32(a))>=0&&a;){q^=1<<d;a^=b<<d;}return a?null:q}
function factors(f){let out=[];for(let d=1;2*d<=31-Math.clz32(f);d++)for(let r=1<<d;r<1<<(d+1);r++){let j=0,w;while((w=divide(f,r))!==null){f=w;j++;}if(j)out.push([r,j,d]);}if(f!==1)out.push([f,1,31-Math.clz32(f)]);return out}

function gcdInt(a,b){while(b)[a,b]=[b,a%b];return a<0n?-a:a}
function rat(a,b=1n){const g=gcdInt(a,b);return [a/g,b/g]}
const mul=([a,b],[c,d])=>rat(a*c,b*d),add=([a,b],[c,d])=>rat(a*d+c*b,b*d);
const eq=([a,b],[c,d])=>a*d===b*c, pow=n=>1n<<BigInt(n);
const P=(m,d=1)=>Array.from({length:m},(_,i)=>{const v=pow(2*d*(i+1));return rat(v-1n,v)}).reduce(mul,rat(1n));
const deg=a=>31-Math.clz32(a);
function joint(n,a,b){
 const m=n>>1,e=n%2,s=m-1+e;
 let w=rat(0n),c=gcd(a,b);
 for(let g=1;g<1<<(Math.min(s,deg(c))+1);g++)if(!mod(c,g)){
   let u=rat(1n,pow(deg(g)));
   for(const [_,r,d] of factors(g)){const [x,y]=P(r,d);u=mul(u,[y,x])}
   w=add(w,u);
 }
 return mul(w,mul(P(s),rat(1n,pow(2*m+e))));
}
let tested=0;const results=[];
for(let n=2;n<=5;n++){
 const m=n>>1,l=m+(n%2),total=pow(n*(n+1)/2), stat=new Map();let cop=0n;
 for(let i=0;i<1<<(n*(n-1)/2);i++){
  const e=graph(n,i),a=h(n,e);
  for(let s=0;s<1<<n;s++){
    const b=h(n+1,grow(e,s));const key=a+":"+b;
    stat.set(key,(stat.get(key)||0n)+1n);if(gcd(a,b)===1)cop++;
  }
 }
 for(let a=1<<m;a<1<<(m+1);a++)for(let b=1<<l;b<1<<(l+1);b++){
   const count=stat.get(a+":"+b)||0n;if(!eq([count,total],joint(n,a,b)))throw Error(JSON.stringify([n,a,b]));tested++;
 }
 if(!eq([cop,total],mul(rat(1n,2n),P(m-1+(n%2)))))throw Error('coprime');
 results.push([n,String(cop),String(total),rat(cop,total).map(String)]);
}
const p=Array.from({length:24},(_,k)=>1-2**(-2*(k+1))).reduce((a,b)=>a*b,1);
const a=Array.from({length:24},(_,k)=>1-2**(-(2*k+1))).reduce((a,b)=>a*b,1);
console.log({tested,results,coprimeLimit:p/2,degreeTailConstant:p/(2*a)});
```
