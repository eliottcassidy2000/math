# A scalar Pell clock can lose a factor four, even if read forever

The [primitive dyadic Pell periods](https://github.com/eliottcassidy2000/math/blob/132d033f2f979072c07a959d4d32e5d291eb6ad7/research/collatz-square-spill-primitive-dyadic-pell-periods.md) keep both coordinates of the marked root. Here we keep **the entire time series of only one coordinate**, not just one observation or the first individual equality. In sectors 2 and 6 that stream can have a period four times shorter than the full vector. In sector 3 either stream recovers the full period. This is an exact measurement loss, not an estimate of square-spill existence.

Let M=[[u,Dv],[v,u]] with (D,u,v)=(2,3,2),(3,2,1),(6,5,2). For a primitive vector w=(x,y) and observation precision 2^a, let Δ=M^t w−w. A shift t is invisible to the complete x-stream **iff**
```
Δx≡0 and Dv·Δy≡0 (mod 2^a).
```
For the y-stream the conditions are Δy≡0 and v·Δx≡0. Necessity comes from the zeroth and first observation. Sufficiency follows from the characteristic recurrence: each coordinate separately satisfies z_(j+2)=2u z_(j+1)−z_j. In particular **two consecutive readings determine the entire scalar stream**. In sector 3 both off-diagonal entries are odd, so either observer sees the entire vector. In sectors 2 and 6 the x-observer has a kernel of size 4 modulo 2^a for a≥2, and the y-observer has a kernel of size 2. These are linear state ambiguities; the period loss can attain the same factors at every a≥4.

## Exact one-coordinate periods

Use the following table for D=2 or 6. Each entry is the largest precision exponent at which the power t=2^j is invisible to the named complete stream. The exact period at precision a is 2^j for the least j whose entry is at least a. The full vector has power-of-two period, so the scalar period does too.

| Observer | j=0, D=2 | j=0, D=6 | j≥1, both sectors |
|---|---|---|---|
| x | x odd: 1; x=2 mod4: 3; x=0 mod4: 2 | both odd: 3; otherwise: 2 | y odd: j+2; y even: j+3 |
| y | both odd: 2; otherwise: 1 | x odd: 1; x=2 mod4: 3; x=0 mod4: 2 | x odd: j+1; x=2 mod4: j+2; x=0 mod4: j+3 |

When a coordinate is even the other one is odd by primitivity. A common factor 2^g subtracts g from the requested precision, down to zero. For example for (x,y)=(1,0) and a≥4, the full period in both sectors is 2^(a−1), but the x-only period is 2^(a−3). At modulus 8 the D=6 root (1,1) has constant x-stream, with a four-cycle in the full register. Observing x at more stages cannot rectify this; one needs a cross-coordinate reading or more precision.

**Proof of the table.** For j≥1, write M^(2^j)=[[U,DB],[B,U]]. Squaring gives B→2UB with U odd. In both sectors B at j=1 has valuation two (12 or 20), so v2(B)=j+1. At those powers U≡1 mod4, and the norm relation (U−1)(U+1)=DB² gives v2(U−1)=2j+2. Thus Δx=(U−1)x+DB y and Δy=B x+(U−1)y.
- If y is odd, Δx has valuation exactly j+2. If y is even then x is odd, Δx has valuation at least j+3 and Δy has valuation exactly j+1. Taking min(v2(Δx),2+v2(Δy)) gives the x-column.
- If x is odd, Δy has valuation j+1. If x is 2 mod4 it has valuation j+2. If x is 0 mod4 it has valuation at least j+3 while Δx has valuation j+2. Taking min(v2(Δy),1+v2(Δx)) gives the y-column.
For j=0 insert the two units directly. These minimum valuations remain exact even when one scalar difference cancels more deeply.

## Replay

```js
(D,j,x,y,w)=>{
 if(D===3){if(j===0)return x%2===y%2?1:0;if(j===1)return 1;return j+1;}
 if(j>=1) return w===0?(y%2?j+2:j+3):(x%2?j+1:x%4?j+2:j+3);
 if(D===2)return w===0?(x%2?1:x%4?3:2):(x%2&&y%2?2:1);
 return w===0?(x%2&&y%2?3:2):(x%2?1:x%4?3:2);
}
let tests=0;
for(const [D,u,v] of [[2,3,2],[3,2,1],[6,5,2]])for(let a=1;a<=9;a++){
 const q=2**a;
 for(let x=0;x<Math.min(q,32);x++)for(let y=0;y<Math.min(q,32);y++)if((x|y)&1)
 for(let w=0;w<2;w++){
  let J=0;while(val(D,J,x,y,w)<a)J++;
  let X=x,Y=y,k=0;
  do{[X,Y]=[(u*X+D*v*Y)%q,(v*X+u*Y)%q];if(++k>q*4)throw Error("cycle");}
  while(w===0?(X!==x||(D*v*(Y-y))%q!==0):(Y!==y||(v*(X-x))%q!==0));
  if(k!==2**J)throw Error(JSON.stringify({D,a,x,y,w,k,J}));tests++;
 }
}
if(tests!==24570)throw Error("census");
```

This separates a clock for a projected square mark from a clock for both square roots. It does not determine whether a fixed Collatz spill word has a legal positive simultaneous square lift.
