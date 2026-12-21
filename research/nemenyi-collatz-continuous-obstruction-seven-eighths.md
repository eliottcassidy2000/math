# Down-rounded survival excludes the multiplier exponent at 7/8

The continuous joint Collatz envelope has survival probability **Ω((965907/10⁶)^t)** for every **0<b≤7/8** and every λ>0. This is strictly slower than the coefficient-only rate ρ*. It raises the lower side of the [845/1024 obstruction](./hadamard-collatz-continuous-obstruction-through-845-over-1024.md). Together with the [101/100 upper result](./lagrange-collatz-continuous-intercept-101-over-100.md) and the closed exact-rate endpoint, the continuous critical intercept satisfies **7/8 < b_crit ≤ 101/100**. No integer orbit claim is made.

## The lower grid

The exact second coordinate X=bA+B updates to X/2 or (3X+1)/2. Two leading odd bits produce X≥5/4, with no certificate at either prefix because A>1. From then on track a lower state starting at 1. The dyadic grid is the mantissa-2048 grid above 7/8 up to 2^60. Cap and round every image down. In the implementation scaled heights x=2^20 X are binary floats with only twelve significant bits; even, dyadic comparisons and the 3/2 factor are exact. When x<2^40 the odd addition is also exact (the scaled grid above the wall is integral). At greater x we deliberately use just 3x/2 on the odd branch, which only lowers it. Thus at all surviving states the actual X remains above 7/8.

The 123,392 states have positive integer weights w satisfying
```
500000 (w_even+w_odd) ≥ 965907 w_current,
```
with missing child weight zero. A floating iteration proposes weights, then each inequality is checked in BigInt; the minimum slack in the replay was 451,198,515. Iteration with the constant running cap therefore gives the claimed lower exponential rate. In particular, carrying the grid to a high cap is useful even though the boundary of interest is just below 1. See the [mesh transfer and completeness proof](./nemenyi-collatz-rounded-grid-completeness-and-mesh-shift.md) for why finite lower grids approximate the true rate rather than a separate recurrence.

For strict comparison to ρ*, use the moment trial q=61/125. The two rational bounds U/10⁹ and V/10⁹ checked by raising to power 125 are upper bounds for (1/2)^q and (3/2)^q. Their average is less than 965907/10⁶, and ρ* is no greater than the moment at that q.

```js
function run(bnum,bden,M=1024,iter=1600,cap=24){
const scale=2**20,vals=[];
for(let k=-10;k<=cap;k++)for(let r=M;r<2*M;r++){const x=r*2**k*scale/M;if(bden*x>bnum*scale&&x<=2**cap*scale)vals.push(x);}
const N=vals.length;
function idx(x){let l=-1,r=N;while(l+1<r){const m=(l+r)>>1;if(vals[m]<=x)l=m;else r=m;}return l;}
const ev=vals.map(x=>idx(x/2)),od=vals.map(x=>idx(x<2**40?(3*x+scale)/2:1.5*x));
let a=new Float64Array(N).fill(1),z=new Float64Array(N);
for(let k=0;k<iter;k++){let m=0;for(let i=0;i<N;i++){z[i]=((ev[i]>=0?a[ev[i]]:0)+a[od[i]])/2;m=Math.max(m,z[i]);}for(let i=0;i<N;i++)z[i]/=m;[a,z]=[z,a];}
const w=Array.from(a,x=>Math.round(x*1e15));
let rate=Infinity,slack=Infinity;
for(let i=0;i<N;i++){
 const s=(ev[i]>=0?w[ev[i]]:0)+w[od[i]],d=500000n*BigInt(s)-965907n*BigInt(w[i]);
 if(!Number.isSafeInteger(s)||!Number.isSafeInteger(w[i])||w[i]<=0)throw Error("exact integer");
 rate=Math.min(rate,s/(2*w[i]));slack=Math.min(slack,Number(d));
}
return {bnum,bden,M,N,rate,slack,start:w[idx(scale)]??w[0]};
}

const r=run(7,8,2048,4200,60);
if(r.N!==123392||r.slack<=0||r.start<=0)throw Error("grid certificate");
const Q=1000000000n, U=713012859n, V=1218800250n;
if(2n**61n*U**125n <= Q**125n ||
   2n**61n*V**125n <= 3n**61n*Q**125n ||
   (U+V)*1000000n >= 2n*965907n*Q)throw Error("rho comparison");
console.log(r);
```
