# The whole last row near a dyadic Gilbreath width

The [open-tail count](https://github.com/eliottcassidy2000/math/blob/2e78c9ccd4440512ceb63a6827eccc395c5ff29e/research/lagrange-gilbreath-open-ternary-tail-extinction-recursion.md) detects the 1/2 to 5/9 jump at widths P and P+1 for uniform ternary inputs, with P a power of two. Here is the whole remaining-row distribution, for any fixed signed offset s from P and any remaining width j≥1. This is a synthetic independent-input law, not a model assumed for prime gaps.

Begin with P+s independent {0,1,2} cells. Let p in (0,1) be the probability of 1; the division of the rest between 0 and 2 is arbitrary. Write θ=1−2p, β=2p(1−p), and take absolute differences to depth d=P+s−j. Write D=I+S on a clipped binary row. Then the limiting law of the **actual** row, not just its parity, is:

* **s≤0:** j independent fair bits.
* **0<s<j:** draw s independent Bernoulli(β) bits Z, then choose the length-j row uniformly among solutions of D^(j−s) R=Z.
* **s≥j:** take D^(s−j) of s independent Bernoulli(β) bits.

In particular, at fixed j the extinction probability tends to 2^(−j) for s≤0, and to 2^(−j)(1+θ²)^s for 0<s≤j. The case s=j has exactly the same formula, since the residual is then s independent paired bits. At uniform ternary input j=s=1 gives 5/9. For s>j the extinction probability is the corresponding binary kernel mass in s independent Bernoulli(β) bits.

## Proof by separating dense from sparse Pascal readouts

The parity output R is D^d of the input parity bits. A test u(x) with degree less than j has Walsh expectation θ^wt(u(x)(1+x)^d), with weight taken over F₂. If s≥j, then (1+x)^P=1+x^P, and the two length-s endpoint input windows are disjoint for large P. The parity row is therefore exactly the last case above, before taking a limit.

If s<j set l=j−s>0. A test divisible by (1+x)^l has u=(1+x)^l v, with deg v<s, and its mask is (1+x^P)v. Its expectation is θ^(2wt(v)). This is exactly the Walsh value for testing D^l R against v when D^l R consists of independent Bernoulli(β) bits.

For every other u, write u=(1+x)^l v+w with nonzero deg w<l, and choose Q the least power of two ≥l. Below degree P the remainder mask W is the series
```
w(x)/(1+x)^l = w(x)(1+x)^(Q−l)/(1+x^Q).
```
The numerator is nonzero, has degree below Q, and repeats once per Q coefficients. Adding v can cancel only in its first s positions. Hence the total mask weight grows at least as floor((P−max(s,0))/Q)−1, uniformly in u. The corresponding expectations vanish exponentially for fixed j and s. The limiting measure whose only nonzero Fourier modes are the divisible tests is precisely uniform on each stated fiber. When s≤0 the only divisible test is the zero polynomial, giving the uniform measure.

This also works for fixed s and **j=o(√P)** in total variation: Parseval bounds the parity error by 2^(j/2−1) times the maximum absolute vanished Fourier coefficient, and Q<2l unless l=1, so P/Q dominates j. For the actual ternary row, a surviving value 2 needs an all-even initial cone by the [even-cone law](https://github.com/eliottcassidy2000/math/blob/5a4eecfd7b812d022a33397dc89068fb91173188/research/gauss-gilbreath-ternary-rule90-even-cone-law.md). The probability of any discrepancy from parity is at most j(1−p)^(d+1), independently of the bias among even symbols. This separates the final short-row stencil from the [much earlier high-bit extinction clock](https://github.com/eliottcassidy2000/math/blob/4fda0b975736e8242504caa19b55a132e4cf5cf1/research/erdos-gilbreath-ternary-high-bit-dyadic-extinction-law.md).

## Replay of the whole Walsh vector

```js

const wt=x=>{let n=0;while(x){x&=x-1n;n++;}return n;};
function powD(d){let z=1n;for(let j=0;j<d;j++)z^=z<<1n;return z;}
function prod(a,b){let z=0n;for(let i=0n;a;a>>=1n,i++)if(a&1n)z^=b<<i;return z;}
function law(P,s,j,p){
 const n=P+s,d=n-j,theta=1-2*p,actual=[],benchmark=[];
 for(let k=0n;k<(1n<<BigInt(j));k++){
  actual.push(theta**wt(prod(k,powD(d))));
  if(s>=j)benchmark.push(theta**(2*wt(prod(k,powD(s-j)))));
  else if(j-s>=j)benchmark.push(k===0n?1:0);
  else{
   const Q=powD(j-s),E=1n<<BigInt(j-s);let k0=k,v=0n;
   for(let i=s-1;i>=0;i--){const ii=BigInt(i);if(k0&(E<<ii)){v|=1n<<ii;k0^=Q<<ii;}}
   benchmark.push(k0?0:theta**(2*wt(v)));
  }
 }
 return [actual,benchmark];
}
for(const p of [0.2,1/3,0.7])for(let s=-4;s<=7;s++)for(let j=1;j<=6;j++){
 const P=1024,[a,b]=law(P,s,j,p);
 if(a.some((v,i)=>Math.abs(v-b[i])>1e-10))throw Error([P,s,j,p]);
}

```
