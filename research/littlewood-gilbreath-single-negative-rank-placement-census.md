# Classifying single negative reference sites through width 256

For P=2^d, d≥3, put H=P/2, Q=P/4. A lone negative gate at (v,j) can give full interior rank P−3 only if all of these hold:

1. j & v = 0 and v≥H.
2. n=P−1−v is nonzero and not a power of two.
3. If H≤v<3Q, j is neither Q nor (Q−1)&~v.

These are rigorous all-width obstructions. Every surviving candidate has full rank at all tested dyadic widths through 256. Thus the exact counts at widths 8,16,32,64,128,256 are **2,14,58,202,654,2046**. The all-width upper bound is **3^(d−1)−P/2−2d+3**. Sufficiency beyond 256 is not proved here.

The model is the [simultaneous invisible-toggle ledger](https://github.com/eliottcassidy2000/math/blob/e251e8d547bd67fb7680d6752b75ed6d7c4bef98/research/gilbreath-simultaneous-invisible-toggles-mod-eight.md). At the positive reference the active masks come from exactly one carry and preserve even parity in each Hamming slice. Flipping reference gate (v,j) toggles activation at strictly earlier invisible gate (u,i) precisely when both Lucas factors are odd: j is a submask of P−1−v, and i−j is a submask of v−u. A changed mask is supported in [j,j+v]. Reflecting sources sends (v,j) to (v,P−1−v−j) and preserves rank.

## All-width obstructions

**Early reference.** If j&v is nonzero the reference never changes an activation. If v<H, reflect if needed so j<H. Now j+v<H by the disjoint bits. The only point in the lower half with Hamming weight d−1 is H−1. A changed mask could touch it only if i+u=H−1, which forces i&u=0; that gate was not invisible. Thus the total parity on weight d−1 stays invariant, in addition to the total interior parity. This agrees with the [earliest-depth obstruction](https://github.com/eliottcassidy2000/math/blob/c4d28d4af959b5a933be6233e37dac3311462140/research/gilbreath-single-negative-earliest-layer-central-hole.md).

**Quarter-boundary references.** For H≤v<3Q, take j=Q. The other forbidden position is its reflection. Track parity on the weight-one sources at or below Q. A changed mask cannot hit a point below Q. To hit Q itself it needs i=Q; invisibility then requires the Q-bit of u, forcing Q≤u<H. This is exactly one carry, stopped at the next bit, so the mask is deactivated rather than activated. Among positive masks, a pair of weight-one sources can straddle this set only by swapping the adjacent bits Q and H. Such a gate has i=Q and Q≤u<H and is indeed deactivated. So the quarter-truncated weight-one parity survives on this entire band of reference layers, not just the midpoint layer.

**Power-of-two distance from the apex.** If n=0, flipping the final gate changes no activation. If n=2^s with v≥H, reflect to j=0. Project the masks to exponents modulo 2^(s+1), i.e. reduce modulo z^(2^(s+1))−1 over F₂. Since this modulus equals (1+z)^(2^(s+1)), all masks with u≥2^(s+1) vanish there. For smaller u let n_g=P−1−u. The Lucas flip at (u,i) tests whether i is a submask of n_g−2^s. If u has bit s clear, that subtraction just clears bit s of n_g; no invisible gate is flipped. If u has bit s set, the subtraction sets bit s and clears bit s+1. Every invisible gate flipped therefore has its only clash with u at bit s and i_(s+1)=0. These are exactly the one-carry gates whose adjacent swap crosses the boundary between the low s+1 bits and the higher bits. They are switched off. All other active masks preserve the even Hamming slices of the low s+1 bits after projection. In particular the sum on interior indices divisible by 2^(s+1) survives as a new invariant. At s=0 this recovers the obstruction in the [penultimate parity split](https://github.com/eliottcassidy2000/math/blob/eb670e5567f0fd0e2d381217fc952bcc490b0f28/research/ramanujan-gilbreath-penultimate-sign-two-parity-blocks.md).

## Count and exact finite replay

The total eligible late positions before the other cuts is sum_(0≤n<H) 2^wt(n)=3^(d−1). Delete one for n=0 and two for each of d−1 power-of-two values. Delete H more for the two quarter-boundary positions per layer in the middle band. The line n=Q was subtracted twice in exactly two positions, which gives the claimed upper bound.

The replay tests the rank only for positions not already excluded by proof. A nonzero basis pivot is the lowest set bit of the mask; every update is exact.

```js
const pc=u=>{let s=0;for(;u;u&=u-1)s++;return s;};
function census(P){
 const H=P/2,Q=P/4,G=[];
 for(let u=1;u<P-1;u++){
   const n=P-1-u;
   for(let i=1;i<n;i++){
     const c=pc(i)+pc(n-i)-pc(n);
     if(!c)continue;
     let m=0n;
     for(let a=u;;a=(a-1)&u){m|=1n<<BigInt(i+a);if(!a)break;}
     G.push([u,i,c===1,m]);
   }
 }
 let count=0;
 for(let v=H;v<P;v++){
   const n=P-1-v;
   if(!n||!(n&(n-1)))continue;
   for(let j=0;j<=n;j++){
     if((j&v)||(v<3*Q&&(j===Q||j===((Q-1)&~v))))continue;
     let rank=0;
     const basis=Object.create(null);
     for(const [u,i,a,m] of G){
       const flip=v>u&&i>=j&&!((i-j)&~(v-u));
       if(a===flip)continue;
       for(let x=m;x;){
         const k=(x&-x).toString(16);
         if(basis[k])x^=basis[k];else{basis[k]=x;rank++;break;}
       }
       if(rank===P-3)break;
     }
     if(rank!==P-3)throw Error([P,v,j,rank]);
     count++;
   }
 }
 return count;
}
for(const [P,n] of [[8,2],[16,14],[32,58],[64,202],[128,654],[256,2046]])
 if(census(P)!==n)throw Error("count");
```

This describes frozen references and their simultaneously reachable next-digit responses. The [admissible-gap lift](https://github.com/eliottcassidy2000/math/blob/77cd674039774c22c6897db4043cf89304e83a02/research/gilbreath-frozen-sign-chambers-admissible-prime-gap-lift.md) separates admissibility from consecutiveness and from the wall anchored at 2. Neither the rank census nor the obstructions prove Gilbreath.
