# The 0110 twin reflection and a 144 / 1440 first-descent bound

Start with [the two-site least-gap test](./collatz-0110-fifth-split-double-descent-to-depth-30.md) and the [atlas's marked-band seam](https://github.com/eliottcassidy2000/abstract-structures/blob/e28ec8f959cba671bc3063e8cf57b7cc76165c75/abstract-concepts/collatz-marked-band-minima-and-seam-compatibility.md). A hypothetical minimum is m=25339+24576t and the other mandatory source is p=45217+49152t, t≥0. All conclusions below concern this named chart only.

## A centered twin split

The targets are x=33913+36864t and y=x+4096: p=2m−(2^14−1)/3, and the first odd shortcut then an extra halving on the p leg, versus the first odd shortcut on the m leg, produces the targets. The gap 2^12 forces the first twelve parity decisions to agree; their common word is 101101110101. Their difference after j≤12 steps is 2^(12−j)3^(odd steps so far). The final pair is u=54326+59049t and v=u+6561.

The branches now have opposite parity. For any odd gap g=v−u, the two formal signed differences T(v)−T(u) are u+(3g+1)/2 and −u+(g−1)/2, according to whether u is even or odd. Centering at g makes them opposite affine functions. This gives an exact marked sheet swap in the sense of the archive's [THM-1440 reflection calculation](../01-canon/theorems/THM-1440-reflection-equals-torus.md), not an identification of the two dynamics. The archive's [F_12=144=12²](../07-reflections/supersingularity-triples.md) recalls the twelve levels, but the Collatz count is forced by the gap valuation, not a Fibonacci recurrence.

The previous two-site certificate leaves only t=8s. The even arm then has fixed word 011 and reaches A(s)=61118+531441s; its same marked minimum is m(s)=25339+196608s. The other arm at its odd-slope boundary is 205496+1594323s=3A(s)+22142. The joint (m,A) report modulo 144 remembers exactly s mod 48: the two individual periods are 3 and 16. Modulo 1440 it remembers exactly s mod 480: the two periods are 15 and 160. Thus multiplying the report modulus by ten buys one more binary digit and one independent mod-5 digit, not two more parity steps.

## First hit, not merely terminal drift

Since A has odd slope, its next k parity bits are in bijection with s mod 2^k. Also A(s)/m(s)≤531441/196608. Suppose the first j steps on this arm have not descended. At every odd step its pre-step value z is at least m≥25339, so its multiplier, including the +1, is exactly (3+1/z)/2≤(3+1/25339)/2. At an even step the multiplier is 1/2. Therefore a surviving prefix with o odd steps necessarily satisfies

    531441 · 76018^o ≥ 196608 · 25339^o · 2^j.

This is uniform for all s≥0, not an asymptotic replacement of the +1. Let b_j be the least allowed o; apply Pascal recurrence discarding states with o<b_j at **each** prefix. Divide by 2^(k+3) to include the initial mod-8 elimination.

| further steps k | final b_k | upper bound on remaining fraction of all t classes | using only the terminal inequality |
|---:|---:|---:|---:|
|144|90|0.000020357|0.000212118|
|1440|908|2.433 × 10^−26|1.764 × 10^−24|

These are upper bounds, not claims that the counted classes actually survive. They tend to zero as k grows even with just the final inequality, since b_k/k→log(2)/log(3+1/25339)>1/2 and the binomial upper tail is exponentially small. A density-zero set may still contain individual obstructions.

## Integer replay

```js
function gate(k){
const DP=Array(k+1).fill(0n);let a=DP.slice();a[0]=1n;
const P=[1n],Q=[1n];for(let s=1;s<=k;s++){P[s]=76018n*P[s-1];Q[s]=25339n*Q[s-1];}
let b=0, den=196608n;const checkpoints={};
for(let j=1;j<=k;j++){
 den*=2n;while(531441n*P[b]<den*Q[b])b++;
 const next=DP.slice();for(let s=b;s<=j;s++)next[s]=a[s]+(a[s-1]??0n);
 a=next;
 if([12,32,144,1440].includes(j)){
 let x=1n,raw=0n;for(let s=0;s<=j;s++){if(s>=b)raw+=x;x=x*BigInt(j-s)/BigInt(s+1)}
 const y=a.reduce((u,v)=>u+v,0n);checkpoints[j]={b,n:y.toString(),terminal:raw.toString(),d:(2n**BigInt(j+3)).toString(),
 log2: Math.log2(Number(y.toString().slice(0,16)))+(y.toString().length-16)*Math.log2(10)-j-3};
 }
}return checkpoints;}
const a=gate(1440);
if(a[144].b!==90||a[1440].b!==908)throw Error("threshold");
if(a[144].n!=="3631693359905880585247379101924521585068")throw Error("144 census");
if(BigInt(a[144].n)*1000000000n>=20357n*BigInt(a[144].d))throw Error("144 bound");
if(BigInt(a[1440].n)*10n**29n>=2433n*BigInt(a[1440].d))throw Error("1440 bound");
```
