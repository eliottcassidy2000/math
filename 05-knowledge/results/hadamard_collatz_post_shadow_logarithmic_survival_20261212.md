# Collatz stays above the starting height after the negative-cycle shadow ends

For the strong tournament counts N(w)=77·2^w−33 and 77·2^w−31, Euclid's [negative-cycle shadow calculation](https://github.com/eliottcassidy2000/math/commit/ee9eff1cf890592ec179dae81b07f4bbe526c65f) gives an exact exit at shortcut time w:
  
  X_0 = a D^j + b,  D=2187,  w=w_0+11j,  11≤w_0≤21.

Here a is a positive odd integer and b is a fixed negative cycle point in each of the 22 cases. The starting scale is Θ(2048^j). This note addresses what happens AFTER the shadow, with no assumption on the subsequent parity word.

**Persistence after exit.** Fix any ε>0. After the initial exit divisions and through the next floor((1−ε) log j/log log j) odd steps with their full dyadic divisions, all heights are still D^j exp(o(j)), uniformly over those steps and all 22 cases. Their logarithmic exponent relative to the starts is still log D/log 2048 > 1. In particular all intermediate shortcut heights on this post-exit segment are above the original N(w) once w is large enough. This is finite and does not settle convergence.

## Bound the divisions recursively rather than imposing a parity word

Remove initial powers of 2 only if the exit is even. After this and after i odd steps and their dyadic divisions, write the current state as
  
  X_i = (3^i a D^j + B_i)/2^s_i
  
with B_0=b. If X_0 was already odd, s_0=0. Otherwise s_0=ν₂(aD^j+b), with b odd in that case. To take the next accelerated step set
  
  B_(i+1)=3 B_i + 2^s_i,
  s_(i+1)=ν₂(3^(i+1) a D^j + B_(i+1)).

The latter is the entire denominator valuation, not the valuation increment. B_i is odd after the first odd step: if s_0=0 then the exit was odd and b was even, and thereafter s_i≥1. Also log max(2,|B_i|)=O(i+1+s_i) because s_i is nondecreasing and B_i is a sum of the accumulated affine corrections, each with weight at most 3^i 2^s_i.

Apply the rational case of [Kunrui Yu's p-adic logarithmic-form bound](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/en/publishing-house/journals-and-series/acta-arithmetica/all/89/4/110761/p-adic-logarithmic-forms-and-group-varieties-ii): for fixed D and varying nonzero odd rational α, ν₂(D^j α−1) is bounded above by a constant times max(1,h(α)) log(j+2), when the expression is nonzero. This is the two-rational-base bound with exponent vector (j,1), one base fixed. Use α=−3^(i+1) a/B_(i+1); signs do not matter, and positivity of the actual numerator excludes zero. The bound also controls the initial divisibility if the exit was even. For some absolute K on this finite seed family,
  
  s_(i+1)+i+2 ≤ K log(j+2) · (s_i+i+1),    s_0=O(log(j+2)).

Therefore s_i+i+1 ≤ (K' log(j+2))^(i+2) for all i. Uniformly for the claimed number of odd steps this is j^(1−ε+o(1))=o(j). The numerator's exponential term is D^j exp(o(j)); the affine term is exp(o(j)), and the whole denominator is exp(o(j)). This proves persistence. During the intermediate halving operations the minimum is at their endpoint; the initial odd step of the shortcut rises. The same argument works for any fixed D odd and a sequence of positive exits aD^j+b with a lower initial exponential base. No progress of the parity sequence is assumed.

## What the first dyadic tail actually does

Take Y=X_exit when even and Y=3X_exit+1 when odd, so Y=A D^j+B with A,B odd. On j=e+2k, e∈{0,1}, let r=−B/(A D^e). If r is not 1 modulo 8, ν₂(Y) is constant on that parity and equals 1 or 2. Otherwise D²=3^14 generates the group 1+8 Z₂ (ν₂(D²−1)=3), and there is exactly one two-adic address κ with (D²)^κ=r. On this live parity
  
  ν₂(Y)=3+ν₂(k−κ).
  
The first-tail valuations are unbounded on exactly twelve of the 44 (seed, width mod 22) phases, six on each original seed. In a live phase there is exactly one residue k mod 2^t for v₂(Y)≥3+t. Yu's bound explains why the arbitrary extra bits available along this inverse address cannot, for large widths, spend the linear-in-j budget needed to undo the superlinear excursion.

## Integer replay of the 44 phases and first eight lifted bits


```js
function mod(a,b){return(a%b+b)%b}
function pow(a,n,m){let y=1n;for(;n;n>>=1n,a=a*a%m)if(n&1n)y=y*a%m;return y}
const T=x=>(x&1n)?(3n*x+1n)/2n:x/2n,D=2187n;
for(const c of [-33n,-31n]){
 let live=0;
 for(let w=11;w<=21;w++){
  let b=c,a=77n;for(let i=0;i<w;i++){if(b&1n)a*=3n;b=T(b)}
  let A=a,B=b;if(!(b&1n)){A*=3n;B=3n*B+1n}
  for(let e=0n;e<2n;e++){
   const C=A*D**e,F=(k,m)=>mod(C*pow(D*D,k,m)+B,m);
   if(F(0n,8n)!==0n){for(let k=1n;k<32n;k++)if(F(0n,8n)!==F(k,8n))throw Error('constant');continue}
   live++;let a0=0n;
   for(let t=1n;t<=8n;t++){
    const m=1n<<(3n+t),s=1n<<(t-1n);
    const h=[a0,a0+s].filter(k=>F(k,m)===0n);
    if(h.length!==1)throw Error('lift');a0=h[0];
   }
  }
 }
 if(live!==6)throw Error('live count');
}
console.log('44 phases and live-address lifts verified');
```
