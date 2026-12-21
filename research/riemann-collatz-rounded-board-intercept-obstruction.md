# An exact rounded board obstructs the continuous Collatz exponent through b=17/48

This improves the [elementary renewal obstruction at b≤1/13](riemann-collatz-small-intercept-continuous-envelope-obstruction.md). For every **0<b≤17/48** the true continuous marked envelope has fair-bit survival mass Ω((19319/20000)^t). The rate 0.96595 strictly exceeds the multiplicative rate ρ. This does not concern the congruence information of an integer cylinder.

Keep x=bA+B, with exact updates x/2 and (3x+1)/2. After a leading odd step x>1/2. Start a lower comparison board at j=96 on the grid j/192. Use states 68≤j≤5760, maps
```
E(j)=floor(j/2)          (exit if below 68)
O(j)=min(5760,floor((3j+192)/2)).
```
The real coordinate stays strictly above its comparison grid state by monotonicity, including after clipping at the top. Every walk that does not exit therefore remains strictly above b, even at b=68/192, and cannot certify. This is a one-sided deterministic bound, not a floating trajectory sample.

Let the integer-valued operator P sum the two successor values, with zero assigned to exit. The following exact calculation constructs a positive weight v=P^160 1 and verifies 10000 Pv ≥19319 v at every state. The smallest unscaled margin is 1203893959193444380700546665206945709466089334. Positivity then gives P^t 1 ≥(19319/10000)^t v/max(v). Divide by 2^t and include the fixed leading odd step. Since ρ≤ρ(1/2)=(1+√3)/(2√2)<19319/20000, the claimed obstruction follows. For the last strict comparison, square and use √3<1.732051.

```js
const S=192,N=5760,B=68;
function P(v){
 return v.map((_,j)=>j<B?0n:v[Math.floor(j/2)]+v[Math.min(N,Math.floor((3*j+S)/2))]);
}
let v=Array.from({length:N+1},(_,j)=>j>=B?1n:0n);
for(let i=0;i<160;i++) v=P(v);
const q=P(v);
let gap=null;
for(let j=B;j<=N;j++){
 if(v[j]<=0n) throw Error("nonpositive witness");
 const d=10000n*q[j]-19319n*v[j];
 if(gap===null||d<gap) gap=d;
}
if(gap!==1203893959193444380700546665206945709466089334n) throw Error(String(gap));
```

The upper envelope certificates use irreversible prefix cuts. This lower certificate uses the opposite direction of approximation: round only downward and count surviving words on a finite marked board. It does not prove sharpness of 17/48.

## Stronger dyadic board: through 153/200

Refine [Shannon's octave grid](https://github.com/eliottcassidy2000/math/blob/389b91d7755af918cf4eb58b7a58f3d86be9070d/research/shannon-collatz-continuous-exponent-lower-intercept-three-quarters.md) by burning only states at or below 153/200, rather than 3/4. Two initial odd bits put x>1, so start the comparison at grid state 1. The same downstream argument proves survival mass Ω((193183/200000)^t) throughout 0<b≤153/200. For the strict comparison with ρ, use q=39/80: the two powers are strictly below 7132601/10^7 and 12185532/10^7. Raising the rational comparisons to the 80th power verifies both exactly, and their mean is below 193183/200000.

The candidate weight discovery below uses binary64, but all state transitions, cross-products, and the final inequalities are exact on this grid. Its minimum checked integer slack is 13,652,736.

```js
const S=1048576,G=[];
for(let k=-1;k<=24;k++)for(let r=1024;r<2048;r++){
 let x=r*2**k*1024;
 if(200*x>153*S && x<=2**24*S)G.push(x);
}
const N=G.length;
function idx(x){let l=-1,r=N;while(l+1<r){let m=(l+r)>>1;if(G[m]<=x)l=m;else r=m;}return l;}
const E=G.map(x=>idx(Math.floor(x/2))),O=G.map(x=>idx(Math.floor((3*x+S)/2)));
let a=new Float64Array(N).fill(1),z=new Float64Array(N);
for(let k=0;k<2500;k++){
 let m=0;
 for(let i=0;i<N;i++){z[i]=((E[i]>=0?a[E[i]]:0)+a[O[i]])/2;m=Math.max(m,z[i]);}
 for(let i=0;i<N;i++)z[i]/=m;
 [a,z]=[z,a];
}
const w=Array.from(a,x=>Math.round(x*1e10));let gap=Infinity;
for(let i=0;i<N;i++){
 const q=(E[i]>=0?w[E[i]]:0)+w[O[i]];
 const g=100000*q-193183*w[i];
 if(!Number.isSafeInteger(100000*q)||!Number.isSafeInteger(193183*w[i])
    ||!Number.isSafeInteger(g)||!Number.isSafeInteger(w[i])||w[i]<=0)throw Error(i);
 gap=Math.min(gap,g);
}
if(N!==25058||gap!==13652736||w[idx(S)]!==14204616)throw Error("check");
if(7132601n**80n*2n**39n<=10000000n**80n
 ||12185532n**80n*2n**39n<=3n**39n*10000000n**80n)throw Error("rate bound");
```
