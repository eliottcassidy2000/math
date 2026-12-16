# Exact depth budget for negative reference signs in the dyadic Gilbreath lift

At width (P=2^d), (dge3), cap the depth of the **negative reference signs** at (V) (the subsequent invisible toggles need not obey this cap). If (2^{b-1}le V<2^b) and (3le ble d), the exact minimum number of negative signs required to reach the full even interior mod-eight space is

**ceil((d−2)/(b−2)).**

For (Vle3) no number of negative signs suffices. In particular the earliest depth for one sign is (P/2), and two signs suffice at depth (P/4) for (dge4). At depth 127 (128 source positions), the optimal counts at reference caps 4, 8, 16, 32, 64 are **5, 3, 2, 2, 1**. This is a frozen linear sign-transport result, not a realization by consecutive primes.

## Lower bound: one reference sign can only affect a dyadic block

Use the [signed activation formula](https://github.com/eliottcassidy2000/math/blob/e251e8d547bd67fb7680d6752b75ed6d7c4bef98/research/gilbreath-simultaneous-invisible-toggles-mod-eight.md). A sign at (v,j) can change activation only if j is a submask of P−1−v, that is, j & v = 0. Invisible signs themselves do not affect activation, regardless of the other signs. For a gate (u,i) changed by (v,j), the path criterion gives u<v and 0≤i−j≤v−u, so its entire source interval [i,i+u] lies in [j,j+v].

With v<2^b and j & v = 0, j and j+v share their bits above the low b. Thus the altered masks lie in a single aligned block of length 2^b. Neither block endpoint can occur: a mask has minimum i>0 relative to the block's left endpoint unless i is exactly that endpoint (in which case i & u = 0 and the gate is visible); similarly reaching the upper endpoint would require (i mod 2^b)+u=2^b−1, again making i & u = 0. Consequently the only accessible global Hamming weights are s+1 through s+b−1, where s is the weight of the block prefix.

Quotient by the [all-positive Hamming slice space](https://github.com/eliottcassidy2000/math/blob/e805a640ec57152058600bbad57676306cc64388/research/gilbreath-mod-eight-inactive-gates-hamming-slices.md). The full even interior quotient has dimension d−2: it records one total parity at each weight 1 through d−1, subject to their sum being zero. An altered mask from this mark projects into even parities on at most b−1 weights, of dimension at most b−2. By linearity of activation, all projections for k marks are contained in the sum of these k subspaces, even when some changes cancel. This proves the bound and the impossibility for b≤2 (depth zero changes no activations).

## Construction: place midpoint signs in disjoint blocks

For an aligned block starting at B, put one negative gate at (2^(b−1),B). For every gate inside that block, write i=B+i0. The valuation of binom(P−1−u,i) equals that of binom(2^b−1−u,i0), because the higher bits of P−1−u are all ones and the subtraction i0≤2^b−1−u does not borrow out of the block. The ancestor submask tests are also identical after subtracting B. Therefore the [one midpoint theorem](https://github.com/eliottcassidy2000/math/blob/201bbf9399a6b2aa83fbe3295e63e7755549bb7a/research/gilbreath-one-midpoint-sign-full-interior.md) gives the full even space on that block's interior, with no interference from signs in other disjoint blocks. All original positive-reference response masks still belong to the new span: if modified, their supports lie in one selected block interior, where the new span is full; if unmodified, they are still present.

A block with prefix weight s joins the consecutive slice pairs s+1↔s+2, …, s+b−2↔s+b−1 in the quotient. Start at s=0, increase by b−2, and truncate the final start to d−b. Every start is attainable by a distinct prefix and these intervals cover all d−2 pairs. The construction uses 1+ceil((d−b)/(b−2)) signs, exactly the lower bound. The simultaneous-invisibility theorem then upgrades the rank statement to actual attainment of all masks by subsets of invisible gates.

## Replay

This independent binary elimination checks all 36 (d,b) pairs for 3≤b≤d≤10. It tests the constructed banks; the analytical bound covers every possible placement.

```js
const test = (d,b)=>{
 const P=1<<d,L=1<<b,max=d-b, marks=[];
 for(let s=0;;s=Math.min(s+b-2,max)){
   marks.push([L/2,((1<<s)-1)*L]);if(s===max)break
 }
 const pc=x=>{let k=0;for(;x;x&=x-1)k++;return k};
 const basis=[];let rank=0;
 for(let u=1;u<P-1;u++)for(let i=1;i<P-1-u;i++){
   const n=P-1-u;if(!(u&i))continue;
   let active=pc(i)+pc(n-i)-pc(n)===1;
   for(const [v,j] of marks)if(v>u&&i>=j&&((i-j)&(v-u))===i-j)active=!active;
   if(!active)continue;
   let x=0n;for(let t=u;;t=(t-1)&u){x|=1n<<BigInt(i+t);if(!t)break}
   for(;x;){let p=x.toString(2).length-1;if(basis[p])x^=basis[p];else{basis[p]=x;rank++;break}}
 }
 if(rank!==P-3||marks.length!==Math.ceil((d-2)/(b-2)))throw [d,b,rank,marks];
 return [d,b,marks.length,rank];
};
for (let d=3; d<=10; d++) for (let b=3; b<=d; b++) test(d,b);
```
