# A certified 219-row strip beats the primitive half-disk

The half-disk is optimal in the plane density model but **not** among unrestricted primitive projective configurations. The following explicit fixed strip has second-order coefficient strictly below −1.64703140, whereas the half-disk coefficient log(π/6)−1 is strictly above −1.64702961. The gap is small but certified by an integer replay, not inferred from floating point. This does not identify the exact unrestricted coefficient or the optimal strip.

## Explicit rational profile

Take H=220, Q=10^9, and for each row i=1,...,219 set

    w_i = floor(Q sqrt(H²−i²)/(Hi)),
    W = Σ φ(i) w_i = 105034303935,
    l_i = w_i/W.

Fill slope interval [−l_i/2,l_i/2] at density φ(i), so the total mass is one. For an integer projective frame at scale N, take all primitive columns (a,i) with |a/(iN)|≤l_i/2. Each row contributes Nφ(i)l_i+O_i(1) columns. The [fixed-strip realization and kernel formula](https://github.com/eliottcassidy2000/math/blob/87f3bf05df0d6055c9ec873ecca22d0e95a2ffb6/research/absolute-shtuka-projective-thin-saturated-interval-program.md) gives the coefficient from this profile; using the actual column count N+O(1) changes no limit. The intervals approximate an elliptical profile before horizontal scaling, but the weights are the actual rowwise totients, not a planar density approximation.

Put m_i=φ(i)w_i/W, u=w_i+w_j, v=|w_i−w_j|. The energy is

    −3/2 + Σ_i [m_i² log(w_i/W) + 2 m_i log i]
      + Σ_(i<j) φ(i)φ(j)/(2W²)
            · [u² log(u/(2W)) − v² log(v/(2W))].

The expansion follows by integrating the log-distance kernel over pairs of centered intervals; the constant quadratic terms from all pairs sum to −3/2. A zero v term is zero.

## Integer certificate

All weights below are determined by exact integer square roots. For log(a/b), a power of two rescales the quotient into [1,2). Use the series log x=2Σ z^k/k over positive odd k, z=(x−1)/(x+1), through k=89, at fixed scale S=10^35. Here |z|≤1/3; the omitted analytic tail is below 3^(-89). The initial rounding and each fixed-point multiplication errs by less than 1/S. In the recurrence the contraction is at worst 1/9, so each scaled odd power has error less than 4 in units of 1/S. Including the final integer divisions and the power of two adjustment (|k|<64 here), each computed logarithm has absolute error below 10^(-29). The sum of absolute rational multipliers on these logs is less than 10^10 by i≤219, φ(i)≤219, w_i≤W and Σm_i=1; the energy error is therefore below 10^(-19). The comparisons shown have much more slack. For the disk use the rational π lower bound 3.14159265358979, verifiable by the alternating Machin series π=16 arctan(1/5)−4 arctan(1/239).

```js
function verify(){
const H=220n,S=10n**35n, A=10n**9n;
function isqrt(n){let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){const y=(x+n/x)/2n;if(y>=x)return x;x=y;}}
const c=Array.from({length:Number(H)},(_,i)=>i);for(let p=2;p<c.length;p++)if(c[p]===p)for(let i=p;i<c.length;i+=p)c[i]=c[i]/p*(p-1);
const w=[0n];for(let i=1n;i<H;i++)w.push(isqrt((A*A*(H*H-i*i))/(H*H*i*i)));
const q=w.map((a,i)=>a*BigInt(c[i])),W=q.reduce((a,b)=>a+b,0n);
function series(a,b){let z=(a-b)*S/(a+b),zz=z*z/S,t=z,R=0n;for(let k=1n;k<=89n;k+=2n){R+=t/k;t=t*zz/S;}return 2n*R;}
const ln2=series(2n,1n);
function L(a,b){let k=0n;while(a>=2n*b){b*=2n;k++;}while(a<b){a*=2n;k--;}return series(a,b)+k*ln2;}
let U=-3n*W*W*S;
for(let i=1;i<w.length;i++){
 U+=2n*q[i]*q[i]*L(w[i],W)+4n*W*q[i]*L(BigInt(i),1n);
 for(let j=1;j<i;j++){
  const u=w[j]+w[i],v=w[j]-w[i];
  U+=BigInt(c[i]*c[j])*(u*u*L(u,2n*W)-(v?v*v*L(v,2n*W):0n));
 }
}
const D=2n*W*W*S;
const piLow=314159265358979n, B=100000000000000n;
const disk=L(piLow,6n*B)-S;
if(!(100000000n*U< -164703140n*D && 100000000n*disk> -164702961n*S))throw Error("failed");
return {W:String(W),scaledEnergy:String(U*10n**15n/D),diskLower:String(disk*10n**15n/S), wFirst:w.slice(1,8).map(String)};
}
console.log(verify());
```

The fixed-point outputs at scale 10^15 are −1647031420382222 for the strip and −1647029583378655 for the lower estimate of the disk. This explicitly enters the thin branch of the [compactness and cusp reduction](https://github.com/eliottcassidy2000/math/blob/5daf9d8fd0e182d888b9656ccb64092ac10459a7/research/absolute-shtuka-projective-global-compactness-cusp-reduction.md). The finite-width attainment theorem, if applied, does not imply that 219 is optimal or minimal.

## A slightly narrower certificate

A scaled ellipse of height 215.5 yields a weaker but still strict example on **215 rows**. In the same replay set H=431n and I=216n; set the totient-array length to Number(I), iterate weights for i<I, and replace H*H-i*i by H*H-4n*i*i. Here W=102910085193 and the scaled energy is −1647029758482757 at scale 10^15, still below the disk's certified lower value. Equivalently replace the strip comparison threshold by −164702970n. This is a width upper bound for the first winning strip, not a width lower bound.
