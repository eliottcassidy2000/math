# The penultimate boundary sign gives exactly two parity blocks

Let (P=2^d), (d\ge3). Use the [frozen signed transport and simultaneous mod-eight edit lemma](https://github.com/eliottcassidy2000/math/blob/e251e8d547bd67fb7680d6752b75ed6d7c4bef98/research/gilbreath-simultaneous-invisible-toggles-mod-eight.md), with one negative boundary gate `(h,0)`. Whereas [h=P/2 gives full even interior rank P−3](https://github.com/eliottcassidy2000/math/blob/201bbf9399a6b2aa83fbe3295e63e7755549bb7a/research/gilbreath-one-midpoint-sign-full-interior.md), **h=P−2 gives rank P−4**. The reachable masks are exactly the even masks on each of the odd and even interior source sets separately. In particular no combination can realize the pair {1,2}, but every pair of interior positions of the same index parity can be realized.

## Proof

For `(u,i)` put `n=P−1−u, N=C(n,i)`. Eligible gates have N even. Activation is `(N/2 mod 2) XOR [u<h and i submask of h−u]`, and the mask is `z^i(1+z)^u`. This is the Lucas activation test of the linked proof. At the penultimate sign, the second argument is `n−1`.

**Upper bound.** The only possible two-source mask crossing source parity has u=1. Then `n=P−2` and eligible i are odd; valuation exactly one is equivalent to i=1 mod 4, which is also exactly the submask condition for n−1 on such i. Thus every u=1 response cancels. If u is even, the mask is even and supported in one parity. If u>1 is odd, the submasks of u split into even and odd in equal even counts, because u has at least two set bits. Both parities are therefore conserved.

**Within slices.** Write P=2H. Use the same lift `(v,j) -> (2v,2j+epsilon)` as at the midpoint. The downstream binomial valuation is unchanged: when adding i to n−i, the two new low bits are complementary and cause no carry. For epsilon=1 the sign cannot affect activation since `h−2v` is even. For epsilon=0 the Lucas test divides by two to `j submask of H−1−v`. That is the unsigned downstream binomial's oddness test at width H, so it is zero on eligible gates. Thus both parity blocks inherit all [even within-slice masks](https://github.com/eliottcassidy2000/math/blob/e805a640ec57152058600bbad57676306cc64388/research/gilbreath-mod-eight-inactive-gates-hamming-slices.md), with slice weight measured after dropping the low index bit. The even block has slices 1 through d−1, and the odd block 0 through d−2 after dropping the exterior sources.

**Between slices.** Take u=3 and any even k with `0<=k<P/4`. Both i=4k+1 and i=4k+3 are eligible and active: n=P−4, the low bits of either i start a carry chain of exactly two, and both are submasks of P−5 because k is even. The four-point mask is the interval from i through i+3. Write a=wt(k), so wt(k+1)=a+1. For i=4k+1 the two even positions have equal slice weight a+1, and the two odd positions have weights a and a+1. For i=4k+3 the two odd positions have equal weight a+1, and the two even positions have weights a+1 and a+2. The even k attain every a from 0 to d−3. Removing the equal-weight pairs with the within-slice masks gives every consecutive slice connection in each parity block. The result follows, including simultaneous realizability by the last-gate valuation lemma.

## Typed transfer and boundary

Only the actual *linear response masks* are the moves. The conservation law consists of the two index-parity sums, not merely the absence of two-source generators. The four-source gates join all slices in each block; failing to include those gates in a probe menu would falsely suggest additional invariants. This is the same test one can apply to coupled repair banks: quotient by all verified internal moves before counting unseen inter-block break bits. It does not convert a toy bit budget into a physical read budget.

[Odlyzko, §4](https://doi.org/10.2307/2152962) grouped surviving nonbinary sites only after actual prime differences had been computed, carrying enough adjacent sites to continue the exact recursion. The proof here operates on frozen comparison signs and does not supply that prime-dependent collar, nor say that the two sign references are realizable on prime gaps.

## Exact replay

Mod-four Pascal tables and binary elimination give the following ranks with h=P−2: `(P,rank)=(8,4),(16,12),(32,28),(64,60),(128,124)`.

```js
function ranks(P){
let C=[[1]];for(let n=1;n<P;n++)C.push(Array.from({length:n+1},(_,i)=>((C[n-1][i-1]??0)+(C[n-1][i]??0))&3));
let gs=[];for(let u=1;u<P;u++)for(let i=1;i<P-1-u;i++)if(!(C[P-1-u][i]&1)){let v=0n;for(let j=u;;j=(j-1)&u){v|=1n<<BigInt(i+j);if(!j)break;}gs.push([u,i,v,C[P-1-u][i]>>1]);}
return Array.from({length:P-1},(_,h)=>{let b=[],r=0;for(let [u,i,v,q] of gs)if(q^(u<h&& (i&(h-u))===i?1:0)){while(v){let k=v.toString(2).length;if(!b[k]){b[k]=v;r++;break;}v^=b[k];}}return r;});}
for(const P of [8,16,32,64,128]) {
  const r=ranks(P);
  if(r[P-2]!==P-4 || r[P/2]!==P-3) throw Error("rank");
  console.log(P,r[P-2]);
}
```
