# Rule 30 clock parity stays mixed for a growing logarithmic time window

The [fixed-time parity theorem](https://github.com/eliottcassidy2000/math/commit/db9e27d5b334551e3b6fcf5335c764d4a7aa06a1) used a signed cancellation witness in an otherwise zero block. A fair tape activates that cancellation much more often. If a nonzero parity character has latest selected time j≥1 on a uniform binary ring of m≥4j−1 sites, then

    | E (−1)^(selected parity sum) |
         ≤ (1−2^(−j))^floor(m/(4j−1)).

As a consequence, for any fixed ε>0, the probability of **any specified entire parity history** from time 0 through t is (1+o(1))2^(−t−1), uniformly over the history, whenever

    t ≤ log₂ m − (2+ε) log₂ log₂ m.

Thus the odd tetrahedral seam clocks survive this growing time window at fraction (1+o(1))2^(−t). The result uses spatially fair cyclic initial data, not Hadamard's [critical biased inverse-noise model](https://github.com/eliottcassidy2000/math/commit/384daaaadf656c6ac15a660aaa959ab9eb9d51a3), and makes no claim about an isolated-seed center.

## The outer light-cone gate is exactly fair in independent stages

Use the parity identity p_j=Σ_i x_i^(j−1)(1+x_(i+1)^(j−1)) over F₂. Fix an outer pair a,b with b−a=2j−1. Only one summand meets both endpoints, and only time j contributes to its mixed Boolean derivative. The left endpoint enters its factor with coefficient one; the right endpoint can affect the other factor only by taking the right-neighbor input at every one of the j−1 steps. The derivative along each such step is 1 plus that step's center bit. Therefore

    ∂_a ∂_b (selected parity sum)
       = Π_(r=1)^(j−1) [1+x_(b−r)^(r−1)].

All these center bits depend solely on unmarked input sites between a and b. More precisely, the r-th bit is left-permutive in x_(b−2r+1), and its other inputs have strictly larger indices, at most b−1. As r increases these leading sites are distinct and decreasing. Under independent fair interior bits, the gates are consequently independent fair bits. Their product is one with probability 2^(−(j−1)); the case j=1 is an empty product.

## Sample disjoint pairs and cancel conditional on the interior

Use floor(m/(4j−1)) pairs, taking their starts 4j−1 apart around the cycle. Any selected endpoints belonging to different pairs lie more than 2j−1 apart along either connecting direction. No summand in the whole parity character contains marked bits from two different pairs, including across the cyclic seam.

Now condition on all the unmarked bits. The resulting parity polynomial is a sum of functions on separate two-bit pairs plus a constant. For each pair whose mixed derivative is one, the conditional average of its sign has absolute value exactly 1/2, because the function is xy plus an affine term. For every other pair the absolute value is at most one. The mixed-derivative events depend on disjoint interiors, so averaging gives one factor 1−2^(−j) per pair. This proves the bound without needing to synchronize an entire signed transfer row.

For the character involving only time zero the average is exactly zero. If m≥4t−1 and t≥1, summing the character bounds gives relative pointwise error at most

    2^(t+1) exp[−m/(8t 2^t)].

Here the number of characters grows exponentially in t, but the exponent grows faster than t in the stated window. Conditioning on odd p₀ multiplies the all-odd history probability by exactly two. At dyadic seam lengths the initial odd word has full period, so passing to rotations cancels the same factor m in numerator and denominator.

The replay checks all 5,461 binary interiors through radius seven for both the mixed derivative and the exact gate distribution, and evaluates 366,848 literal cyclic histories as controls.

```js
const r30=(l,b,r)=>l^(b|r);
function eval(j,w,a,b){
 const L=8*j+4,z=3*j+1,e=z+2*j-1;
 let v=Array(L).fill(0);v[z]=a;v[e]=b;
 for(let k=z+1;k<e;k++)v[k]=w>>(k-z-1)&1;
 let g=0;
 for(let t=0;t<j;t++){
  if(t<j-1)g|=v[e-t-1]<<t;
  v=v.map((x,i)=>r30(v[i-1]??0,x,v[i+1]??0));
 }
 return [v.reduce((s,x)=>s^x,0),g];
}
let checked=0;
for(let j=1;j<=7;j++){
 const H=new Uint32Array(1<<(j-1));
 for(let w=0;w<1<<(2*j-2);w++){
  const [x,g]=eval(j,w,0,0),y=eval(j,w,1,0)[0],z=eval(j,w,0,1)[0],t=eval(j,w,1,1)[0];
  if((x^y^z^t)!==+(g===0))throw Error(['gate',j,w,g]);
  H[g]++;checked++;
 }
 if(H.some(q=>q!==1<<(j-1)))throw Error('gate distribution');
}
const pc=x=>{let n=0;for(;x;x&=x-1)n^=1;return n;};
let rings=0;
for(const m of [8,11,12,15,16,18]){
 const L=(1<<m)-1,K=3,H=new Int32Array(1<<(K+1));
 for(let w=0;w<=L;w++){
  let x=w,v=0;
  for(let j=0;j<=K;j++){
   v|=pc(x)<<j;const a=((x<<1)&L)|(x>>(m-1)),b=(x>>1)|((x&1)<<(m-1));x=a^(x|b);
  }
  H[v]++;rings++;
 }
 for(let s=1;s<H.length;s++){
  const j=31-Math.clz32(s),F=H.reduce((z,n,v)=>z+(pc(s&v)?-n:n),0);
  const cap=j===0?0:(1-2**(-j))**Math.floor(m/(4*j-1));
  if(Math.abs(F)/(L+1)>cap+1e-12)throw Error(['character',m,s,F,cap]);
 }
}
console.log({checked,rings});
```
