# The near-balance phase oscillates at every nondegenerate independent bias

Give repeat A probability p and switch B probability 1−p, independently, with 0<p<1. In the stationary reference omission model, the normalized near-balance prefactor is **nonconstant for every such p**. This combines positive-probability concentrating cylinders with an integer certificate on the intermediate bias interval [0.59,0.67]. It is not a statement about unrestricted #600/#1033.

Let λ=3/2, α=−log(p)/log(λ), and let T be the stationary ratio after a forced B. Existence and independence of the starting row follow from the positive B^5 block, as in [the stationary fair calculation](https://github.com/eliottcassidy2000/math/blob/4bff0ca031ede68f55c8d7514b39b423423eb835/research/erdos-dyadic-seam-defect-spectrum-stationary-scaling-law.md): the block still has positive probability. The small-defect suffix B A^j B has probability (1−p)^2 p^j and tests T≤z λ^j. Thus at z=c λ^(−n) for large n the sublevel probability, divided by p^n, is (1−p) E[p^ceil(log_λ(T/c))]. Its normalized phase is this expression divided by c^α. Right continuity means that any strict separation also holds at nearby continuity phases.

## Concentrating cylinders

If a suffix repeated k times costs s^k and forces T into an interval of length O(r^k), where s>r, the phase cannot be constant. The weighted log-circle distribution of T is then nonuniform: the smooth coordinate change and positive bounded tilt preserve the lower concentration bound. The phase is its convolution with the periodized one-sided exponential, which has no zero Fourier coefficients. Equivalently, the positive CDF sum has an increment too large to be locally Lipschitz, so cannot be an exact power on that phase range. See [Weil's fair cylinder](https://github.com/eliottcassidy2000/math/blob/f280399c6af12280fa7f48a2532957fd306dd0ea/research/weil-erdos-near-balance-log-phase-nonconstant.md) and [Lagrange's inverse phase formula](https://github.com/eliottcassidy2000/math/blob/7410be5182ee8c5e934e53f0146ca2e881ed8b4e/research/lagrange-erdos-fair-near-balance-phase-is-nonconstant.md).

- For p≤1/5 use pure B. Its primitive matrix has simple Perron root ρ>3, and the other roots of x³−4x−16 are a nonreal pair of modulus 4/√ρ. Thus the projective contraction rate is 4/ρ^(3/2)<4/5, strictly below switch probability even at the endpoint.
- For 1/5≤p≤59/100 use [Hadamard's doubled BBA block](https://github.com/eliottcassidy2000/math/blob/4a12b45cff592dc55dcc20857ca8f074fdc4d3bc/research/hadamard-erdos-fair-near-balance-log-phase-oscillates.md). Its ratio is (21−5√17)/(21+5√17)<1/104, whereas p(1−p)^2≥min(16/125,99179/1000000)>99/1000, so the block probability p²(1−p)^4 is larger. The endpoint minimum follows by differentiating p(1−p)^2.
- For p>2/3 use pure A: the eventually reset second ratio is 1/6 and the first contracts by 2/3 per repeat. Appending a forced B is Lipschitz on the invariant region, so the stationary T is within O((2/3)^k) of 3/2 on that suffix. Its cost p^k is larger.

## Exact bridge on [59/100,67/100]

The normalized prefactor at c=23/20 is strictly larger than at c=137/100 throughout the remaining interval. Adapt [Fermat's five-vertex enclosure](https://github.com/eliottcassidy2000/abstract-structures/blob/66d23ee894bb398fabd226280043f3991fa7fe59/abstract-concepts/erdos-fair-near-balance-phase-oscillation-certificate.md) to 19 letters. For every word with k repeats, maximize the ceiling exponent at c=23/20 and minimize it at c=137/100 over the five vertices. The post-switch ratio is linear-fractional with positive denominator, so these bound all earlier stationary rows. Shift each ceiling exponent by +7 to get a nonnegative exponent e, multiplying both comparisons by the same p^7. Thus two polynomials with nonnegative monomials p^(k+e)(1−p)^(19−k) bound the expectations below and above, respectively; call them L,U. Since (137/115)^7>(3/2)^3 and p<1, the comparison follows from L>p^(3/7) U. Partition into intervals of width 1/10000. Bound each factor p and 1−p independently at the appropriate endpoint, then raise to the seventh power and compare integers. The following exact replay verifies all 800 intervals.

```js
const N=19, bank=Array.from({length:2},()=>Array.from({length:N+1},()=>Array(10).fill(0n)));
const raw=[[0n,6n,1n],[1n,6n,0n],[3n,2n,0n],[3n,2n,2n],[0n,1n,1n]];
const pw=[];
for(let e=-7;e<=2;e++) pw.push(e<0
  ? [2n**BigInt(-e),3n**BigInt(-e)]
  : [3n**BigInt(e),2n**BigInt(e)]);
function ix(x,z,d){
  for(let i=0;i<pw.length;i++){
    const [a,b]=pw[i];
    if(x[1]*d*b<=4n*(x[0]+x[2])*z*a) return i;
  }
  throw Error("exponent range");
}
function rec(x,d,k){
  if(d){
    rec(x.map(([u,v,w])=>[4n*u,6n*v,v]),d-1,k+1);
    rec(x.map(([u,v,w])=>[v,4n*(u+w),4n*u]),d-1,k);
    return;
  }
  let l=0,h=9;
  for(const r of x){l=Math.max(l,ix(r,23n,20n));h=Math.min(h,ix(r,137n,100n));}
  bank[0][k][l]++; bank[1][k][h]++;
}
rec(raw,N,0);
const Q=10000n,M=N+9;
function polynomial(z,P,S){
  let x=0n;
  for(let k=0;k<=N;k++) for(let e=0;e<10;e++) if(z[k][e])
    x+=z[k][e]*P**BigInt(k+e)*S**BigInt(N-k)*Q**BigInt(M-N-e);
  return x;
}
if(137n**7n*8n<=115n**7n*27n) throw Error("phase exponent");
for(let p=5900n;p<6700n;p++){
  const l=polynomial(bank[0],p,Q-p-1n);
  const u=polynomial(bank[1],p+1n,Q-p);
  if(l**7n*Q**3n<=u**7n*(p+1n)**3n) throw Error("comparison at "+p);
}
console.log("800 exact bias intervals verified");
```

All intervals in (0,1) are now covered. The point is not continuity from the fair bias: close to either deterministic end a different short word forces concentration, and the intermediate certificate controls an entire continuum of biases without sampling any stationary distribution.
