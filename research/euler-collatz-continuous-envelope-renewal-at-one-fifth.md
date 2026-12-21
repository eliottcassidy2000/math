# Continuous Collatz envelope survives at a strictly slower rate already at b=1/5

Extend [Riemann's single-region renewal lower bound](./riemann-collatz-small-intercept-continuous-envelope-obstruction.md) from b≤1/13 to **every b≤1/5**, using a finite multilevel height register. There is an exact geometric-mean lower bound Ω((967/1000)^t), which is larger than the multiplier-only rate 0.965906553… . This is for the actual continuous two-coordinate envelope, not the zero-intercept integer-cylinder result.

Set b*=1/5. The second exact coordinate x=bA+B follows O(x)=(3x+1)/2 and E(x)=x/2, starting at x=b. After a single O it exceeds b*. Thereafter use states i=0,…,31 with lower heights h_i=(4+i)/20. For each state apply O^o E^e with 1≤o≤20, 1≤e≤24. Keep the block iff its endpoint from the lower height h_i is at least b*. Put it in the highest available state whose lower height is no larger than that endpoint. From actual x>h_i, all retained blocks stay strictly above b* at all prefixes and end strictly above their selected lower height. This follows because O is increasing and moves a positive height upwards, then E is decreasing in time until the endpoint. The cap at state 31 only weakens the admissible blocks.

Let a_n(i) count valid concatenations of total block length n out of state i. The blocks have unique parsing as nonempty odd and even runs. Write R=967/500. The exact rational certificate below finds positive integers v_i such that every row satisfies
```
sum over blocks i→j of R^(−length) v_j ≥ v_i.
```
All states admit both OE and OOE, so each a_n(i)>0 for n≥2. Induct from the finite base range n=2,…,45, using the largest block length 44, to get a_n(i)≥c R^n v_i with one positive c for all states. Prefixing the single O and dividing by 2^t proves the bound. The argument works without the first envelope coordinate, so every retained word really survives in the full envelope.

## Exact componentwise certificate
The weights were selected numerically, but the verifier uses no floating-point arithmetic.
```js
const v=[82638573,83849656,83868564,84398789,84613405,84654249,85097270,85241558,85854124,85894129,87679235,93772987,94256485,94367669,96601825,96614259,97086327,97257931,97429961,97508033,97969573,98045323,98256965,98341324,98428198,98483105,98513018,98820389,98922297,98926925,99801738,100000000].map(BigInt), D=10n**15n;
const P=Array.from({length:45},(_,k)=>D*500n**BigInt(k)/967n**BigInt(k));
for(let i=0;i<32;i++){
 let x=BigInt(4+i),y=20n,S=0n;
 for(let o=1;o<=20;o++){
   x=3n*x+y;y*=2n;
   for(let e=1;e<=24;e++){
     let z=20n*x/(y<<BigInt(e))-4n;
     if(z<0n)break;
     const j=z>31n?31:Number(z);
     S+=P[o+e]*v[j];
   }
 }
 if(S*1000n< D*v[i]*1004n)throw Error("renewal ratio "+i);
}
```
Even though the permitted blocks have a single odd run and a single even run, retaining the landing height rather than resetting each block to b* lets us recover extra continuation entropy. This does not locate the sharp continuous intercept or prove anything about a specified positive orbit.
