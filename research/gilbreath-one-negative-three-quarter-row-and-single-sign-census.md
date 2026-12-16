# Every single sign in the three-quarter row fills the dyadic interior

The [midpoint boundary construction](https://github.com/eliottcassidy2000/math/blob/201bbf9399a6b2aa83fbe3295e63e7755549bb7a/research/gilbreath-one-midpoint-sign-full-interior.md) takes one negative gate at position 0 in layer P/2. A different row gives a whole interval of working signs: **for every dyadic P≥16, every single negative gate (3P/4,j), 0≤j<P/4, gives rank P−3.** Each reference is tested separately. This is the full even interior space of simultaneous invisible edits in the frozen model.

## Proof

Write P=4Q, H=2Q. Reflection exchanges j with Q−1−j, so it suffices to consider even j. At P=16 the two choices j=0,2 have the following 13 independent gates (the replay reproduces the pivot picks):
```
j=0: (1,3) (1,5) (1,11) (1,13) (2,3) (2,11)
     (3,1) (3,2) (3,9) (3,10) (4,4) (4,5) (4,7)
j=2: (1,1) (1,3) (1,9) (1,11) (2,3) (2,11)
     (3,3) (3,11) (4,4) (4,5) (4,7) (5,3) (6,2)
```
For larger P, the [activation formula](https://github.com/eliottcassidy2000/math/blob/e251e8d547bd67fb7680d6752b75ed6d7c4bef98/research/gilbreath-simultaneous-invisible-toggles-mod-eight.md) for (2u,2i) is the same as at half-width for (u,i), reference (3H/4,j/2). The carry count is unchanged by the added low bit and the Lucas condition divides by two. Induction gives all even differences on the even block {2,4,…,P−4}. On gates (2u,2i+1) the flipped path count is zero because j and 3Q are even, and the old carry count again agrees with half-width. Thus the [positive-slice theorem](https://github.com/eliottcassidy2000/math/blob/e805a640ec57152058600bbad57676306cc64388/research/gilbreath-mod-eight-inactive-gates-hamming-slices.md) supplies all differences within each Hamming-weight slice on the odd interior sites.

Use layer u=1 to attach each odd slice of weight k=2,…,log₂(P)−1 to the even block. For odd i the original activation is i≡1 mod 4. The reference flips this bit exactly when i−j is a nonnegative submask of 3Q−1=P−1−Q, i.e. its Q bit is absent (given i−j<P). Choose odd ℓ<Q of weight k−1. Write i=h+eQ+ℓ with h=0 or H and e=0 or 1. The two e values give complementary flip bits: subtraction of j has a fixed borrow out of the low bits, which toggles the Q bit, and the negative case at h=e=0 has the same false flip as its nonnegative counterpart at h=H. Adding H never changes this test. The original activation also does not depend on h or e, so just one e is active and either h is available. Choose h=H if e=0 and h=0 if e=1, so i has weight k. The active edge {i,i+1} reaches the even core: neither endpoint is outer, and i=P−3 would require k=log₂(P)−1 but ℓ=Q−3 rather than the only low word of weight k−1, namely Q−1.

Two vertices remain. Site 1 attaches by edge {1,2} when j≥2, since no reference path can flip it; at j=0 use (3,1), whose mask is {1,2,3,4}, whose unsigned count P−4 is divisible by four, and whose reference path test is odd since 3Q−3 is odd. Site P−2 attaches by the edge {P−3,P−2} when j≤Q−4. Indeed P−3≡1 mod 4 and the Q bit of P−3−j is then present. At j=Q−2 use the reflected (3,1) gate for reflected reference position 1: the Lucas difference is zero, so the reflected four-site mask is active. In either four-site case, the other three sites are already in the connected even-difference block, so adding one of its pairs leaves an edge to the new site. This gives the full even interior space, and the simultaneous invisibility theorem converts the rank into physically selectable gate subsets *within the frozen signed model*.

## Full single-sign census through P=128

A separate finite replay checks all references. Only signs (v,j) with j a submask of n=P−1−v need examination: for all others toggling that sign cannot change any invisible gate's activation. The following condition predicts **exactly** the full-rank references through 128:
```
v≥P/2, wt(n)≥2,
and not [n≥P/4 and j in {P/4,n−P/4}].
```
Writing P=2^d, this gives 3^(d−1)−2^(d−1)−2d+3 full-rank references, namely 2, 14, 58, 202, 654. The count sums 2^wt(n) over 0≤n<P/2 with at least two bits and subtracts the two excluded positions whenever n≥P/4. **The full predicate is conjectural beyond 128; the entire layer 3P/4 is proved above.** In particular, this complements the [earliest-layer obstruction](https://github.com/eliottcassidy2000/math/blob/c4d28d4af959b5a933be6233e37dac3311462140/research/gilbreath-single-negative-earliest-layer-central-hole.md), without deciding realizability on prime gaps.

```js
function calc(P){const pc=n=>{let k=0;for(;n;n&=n-1)k++;return k;},G=[];
for(let u=1;u<P-1;u++){let n=P-1-u,base=0n;for(let j=0;j<=u;j++)if((j&u)===j)base|=1n<<BigInt(j);
for(let i=1;i<n;i++){const k=pc(i)+pc(n-i)-pc(n);if(k>0)G.push([u,i,k===1,base<<BigInt(i)]);}}
const A=[];let R={},B2=[];
for(let v=0;v<P;v++)for(let j=0;j<P-v;j++){if(v&j)continue;let B=Array(P).fill(0n),r=0,W=[];
for(const [u,i,b,x0] of G){const q=i-j,k=v-u,f=k>0&&q>=0&&(q&k)===q;if(b===f)continue;let x=x0;
while(x){const c=x.toString(2).length-1;if(B[c])x^=B[c];else{B[c]=x;r++;W.push([u,i]);break;}}}
if(P===16&&v===12&&j%2===0)B2.push({v,j,r,W});
const n=P-1-v,Q=P/4,expect=v>=P/2&&pc(n)>=2&&!(n>=Q&&(j===Q||j===n-Q));
if((r===P-3)!==expect)throw Error(JSON.stringify([P,v,j,r,expect]));
if(r===P-3)A.push([v,j]);R[r]=(R[r]||0)+1;}
return {P,n:A.length,R,B2};}
for(const P of [8,16,32,64,128])console.log(calc(P));
```
