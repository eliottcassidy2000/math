# The fixed-edge Rule 30 Cartier clock has one alternating direction

This refines the [fixed-width edge-source decomposition](https://github.com/eliottcassidy2000/abstract-structures/blob/a5344eda4c2f5f91d0df304e50499b3367e2593f/abstract-concepts/rule30-edge-source-dyadic-cartier-clock.md) for the actual public single-seed orbit. Retain finitely many nonlinear source rays on one edge, propagate those sources by the linear Rule 150 operator, then read one fixed site at times m·2^k+δ. Neither the growing interior nor the full center is included.

For either edge direction ε=±1, after the finite preprocessing in the source, the numerator N of the normalized rational section has degrees t^a X^b with 0≤a≤2, −2≤b≤2. The homogeneous denominator is

    Q=(1+tL)(1+tX^ε),    L=1+X+X^(−1),

and each further dyadic section applies M(N)=D(NQ), with D keeping even exponents and halving them. The 15-coordinate calculation sharpens its eventual two-periodicity:

- rank M=10 and rank M²=6;
- on the six-dimensional eventual image, M+I has rank one;
- more precisely, for any preprocessed N,
  
      (M³+M²)N = a(N) · [t+t²X^ε],
      a(N) = N[2,−ε] + N[2,0] + N[2,2ε]  in F₂.

Thus every fixed collection of source rays has **one toggle bit, independent of m≥1**. It either settles on all the dyadic samples or alternates on all of them, for the same stationary site and δ. The bit is computed from the actual preprocessed numerator, not from arbitrary replacement edge data.

## Why varying the sampling base cannot erase the toggle

The numerator of the difference of consecutive eventual phases is a(N)t(1+tX^ε). Dividing by Q cancels the moving denominator, leaving a(N)t/(1+tL). At the fixed read address (degree X⁰ after normalization), the coefficient at time degree m is a(N)[X⁰]L^(m−1). That coefficient is 1 for every m≥1. Over F₂, factor L^(m−1) using the set bits j of m−1. Each factor offers exponent 0 or ±2^j, and the largest nonzero choice cannot be balanced by all smaller ones. Only all-zero choices contribute to X⁰.

In particular the source's three low-edge rays, which already alternate for m=1 at the center and δ=0, alternate for every fixed m≥1. This does not assert anything about the sum with the interior contribution, which can cancel the edge bit.

## Exact finite certificate

```js
const mon=[];for(let t=0;t<3;t++)for(let x=-2;x<=2;x++)mon.push([t,x]);
const bit=(t,x)=>1<<(5*t+x+2);
function rank(vs){
 const lead=Array(15).fill(0);let n=0;
 for(let v of vs)for(let j=14;j>=0&&v;j--)if(v>>j&1){
  if(lead[j])v^=lead[j];else{lead[j]=v;n++;break}
 }
 return n;
}
for(const e of [-1,1]){
 const Q=[[0,0],[1,-1],[1,0],[1,1],[1,e],[2,e-1],[2,e],[2,e+1]];
 const M=v=>{
  let o=0;for(let j=0;j<15;j++)if(v>>j&1){
   const [t,x]=mon[j];
   for(const [a,b] of Q)if(!((t+a)&1)&&!((x+b)&1))o^=bit((t+a)/2,(x+b)/2);
  }return o;
 };
 const B=mon.map(([t,x])=>bit(t,x));
 if(rank(B.map(M))!==10||rank(B.map(b=>M(M(b))))!==6)throw Error("rank");
 for(let j=0;j<B.length;j++){
  const [t,x]=mon[j],u=M(M(B[j])),v=M(u);
  const expect=t===2&&[-e,0,2*e].includes(x)?bit(1,0)^bit(2,e):0;
  if((u^v)!==expect||M(v)!==u)throw Error("toggle");
 }
}
```

The calculation is about the public fixed-seed wing projection. The full Rule 30 prize trace is unresolved.
