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
