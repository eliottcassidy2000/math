# One dyadic relative trace controls every iterated Artin–Schreier factor degree
December 12, 2026. [Lagrange's Rule 30 necklace dictionary](lagrange_rule30_artin_schreier_necklace_dictionary_20261212.md) identifies the bit-parity test with the splitting of the single quadratic pullback f(Y²+Y), the same operator in the [November knot–hyperelliptic archive](hyperelliptic_kernel_catalan_20261129/KNOTS.md). Here every depth of composition has an exact factor-degree formula. This also describes the additive inverse tower used in the Rule 210 reading; it is not a formula for the nonadditive Rule 30 map.

## The factorization law

Let f be irreducible over F₂ of degree d, let a be a root in E_d=F_(2^d), and set A(Y)=Y²+Y, r=2^{v₂(d)}. Let
     
    b = Tr_{E_d/E_r}(a),
    h = min{j≥0 : A^{∘j}(b)=0}.

Thus 0≤h≤r, with h=0 exactly when b=0. These values are independent of which conjugate root is chosen. For each pullback depth k≥1 and s≥0 set R_s=r·2^s and define

    C_s = 0                              if h>0 and R_s<h+k,
          2^min(k,R_s)                    otherwise.
    C_(-1)=0.

Then f(A^{∘k}(Y)) is squarefree. The **only** factor degrees are d·2^s, and their multiplicities are (C_s−C_(s−1))/2^s.

In particular, if h>0, every factor has the **same** degree d·2^s for the least s with r·2^s≥h+k. This includes s=0. When h=0 the factors can instead have several dyadic degrees; the degree histogram depends on d through r and the scale factor d, not on the particular root. At odd d the only statistic is the absolute trace: trace one gives degree d·2^ceil(log₂(k+1)) for every factor. At d=15 and k=4 this means two degree-120 factors for each trace-one parent; trace-zero parents give two degree-15, one degree-30 and three degree-60 factors. At depth one this recovers the original split-or-double rule.

## Why only one primary component matters

On each E_m let F be Frobenius and N=F+1, so N acts by A on field elements. By the [normal basis theorem](https://doi.org/10.1112/S0024610702003782), the Frobenius module is F₂[X]/(X^m−1). With m=R·u, R a power of two and u odd, the factor X+1 has multiplicity R. Its primary component is one nilpotent chain of length R for N. On all other components N is invertible. The primary component is E_R itself, because it is the kernel of F^R−1=N^R. Projection onto it is Σ_{i=0}^{u−1}F^{iR}, the relative trace. Its image lies in E_R and it acts as the identity there, since u is odd.

Take m=d·2^s. The primary projection of a in E_m is still b: E_R∩E_d=E_r and the prime-to-two order u of both relative traces is unchanged; the step 2^s permutes the powers of F^r mod u. In the length-R primary chain an element of positive nilpotence height h has N-adic valuation R−h, whereas zero has no restriction. Thus N^k y=a is solvable in E_m just when h=0 or R−h≥k. Each nonempty fiber has size 2^min(k,R), the kernel size on that chain. For large s the fiber contains all 2^k roots: the derivative of every iterate A^{∘k} is 1, so they are distinct. Each root generates a field containing a, and all these roots now lie in a dyadic extension of E_d. This proves the degree possibilities and shows that C_s−C_(s−1) counts exact-degree roots *above a*. Multiplying by d for all conjugate a and dividing by the factor degree d·2^s gives the multiplicity. The conjugate fibers are disjoint, proving squarefreeness of the full pullback.

## How many parents have a given height?

For each e put r_e=2^{v₂(e)}. Inside E_e the vector space of elements of height at most H≥0 has dimension e−r_e+min(H,r_e). The height is stable under inclusion of finite subfields: the F+1 primary component of an embedded element is its original primary component, by uniqueness of the primary decomposition, and the same nilpotence computation applies. Ordinary divisor inversion therefore gives the cumulative number of degree-d irreducibles whose roots have height ≤H:

    (1/d) Σ_{e|d} μ(d/e) 2^(e−r_e+min(H,r_e)).

Differencing gives the exact height histogram. Together with the factor-degree law, this counts every pullback profile without enumerating degree-d irreducibles. For odd d>1 its two trace classes have equal sizes, as in the original degree-15 calculation.

## Replay

The code computes factorizations independently by gcds with Y^{2^j}−Y on 56 pullbacks (all irreducibles through degree 5 at depths 1–4). It also checks 28 cumulative height bins by enumerating irreducibles through degree 8.

```js
const deg=x=>x===0n?-1:x.toString(2).length-1;
function rem(a,b){const d=deg(b);if(d<0)throw Error('zero');while(deg(a)>=d)a^=b<<BigInt(deg(a)-d);return a;}
function mul(a,b){let c=0n;for(;b;b>>=1n,a<<=1n)if(b&1n)c^=a;return c;}
function gcd(a,b){while(b)[a,b]=[b,rem(a,b)];return a;}
const sq=(a,f)=>rem(mul(a,a),f),Frob=(a,j,f)=>{while(j--)a=sq(a,f);return a;};
function irr(f){const n=deg(f),x=rem(2n,f);let y=x;for(let j=1;j<=n;j++){y=sq(y,f);if(j*2<=n&&gcd(y^x,f)!==1n)return false;}return y===x;}
function compose(f,a){let z=0n;for(let i=deg(f);i>=0;i--)z=mul(z,a)^(f>>BigInt(i)&1n);return z;}
const mu=x=>{let m=1;for(let p=2;p*p<=x;p++)if(x%p===0){x/=p;m=-m;if(x%p===0)return 0;}return x>1?-m:m;};
const v=x=>x&-x;
function read(f){
 const n=deg(f),r=v(n),a=rem(2n,f);let t=0n;
 for(let j=0;j<n;j+=r)t^=Frob(a,j,f);
 let h=0;while(t){t=sq(t,f)^t;h++;}
 return h;
}
let checked=0,levels=0;const examples=[];
for(let n=1;n<=8;n++){
 const r=v(n),H=Array(r+1).fill(0);
 for(let z=1<<n;z<(2<<n);z++){
  const f=BigInt(z);if(!irr(f))continue;
  const h=read(f);H[h]++;
  if(n>5)continue;let a=2n;
  for(let k=1;k<=4;k++){
   a=mul(a,a)^a;const g=compose(f,a),N=deg(g),C=Array(N+1).fill(0),P=[];
   let y=2n;
   for(let j=1;j<=N;j++){
    y=sq(y,g);let count=deg(gcd(y^2n,g));
    for(let e=1;e<j;e++)if(j%e===0)count-=e*C[e];
    if(count%j)throw Error('degree count');C[j]=count/j;
    if(C[j])P.push([j,C[j]]);
   }
   const want=[];let prev=0;
   for(let u=1;;u*=2){
    const R=u*r, c=h&&R<h+k?0:2**Math.min(k,R);
    if(c>prev)want.push([n*u,(c-prev)/u]);
    prev=c;if(c===2**k)break;
   }
   if(JSON.stringify(want)!==JSON.stringify(P))throw Error(JSON.stringify({n,z,h,k,P,want}));
   if(n===3&&k===4&&!examples.some(x=>x.h===h))examples.push({h,P});checked++;
  }
 }
 for(let h=0;h<=r;h++){
  let want=0;for(let e=1;e<=n;e++)if(n%e===0)want+=mu(n/e)*2**(e-v(e)+Math.min(h,v(e)));
  if(want!==n*H.slice(0,h+1).reduce((a,b)=>a+b,0))throw Error('histogram');levels++;
 }
}
console.log({checked,levels,examples});
```
