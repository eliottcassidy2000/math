# A fifty-step square-rival exclusion at terminal cooling 14

This tests the mixed incoming arm left open by the [pure-odd terminal obstruction](https://github.com/eliottcassidy2000/math/blob/0c48b30f6343456c1376664a2ed4d69a3fdb56f6/research/collatz-all-even-cooling-landings-pure-odd-certificate-density.md), and is a separate rail from the [k=2220 square arm](https://github.com/eliottcassidy2000/math/blob/c22065c59c7c55e3ed50a1bf1b1903005afc085e/research/collatz-cooling-fresh-reset-uniqueness-square-arm.md).

**Claim.** Let k≥24 be even and n=2^k w²−1 with w odd. Suppose exactly 14 halvings follow its initial k odd shortcuts. At the terminal cooling landing y=(3^k w²−1)/2^14 there is no smaller square source entering by a fresh edge in at most 50 inverse steps. This tests every lift satisfying these conditions, not just a finite range of w. It says nothing about mixed arms of greater length or different landings. The rail is nonempty and before the seed's first drop: y/n tends to (3/2)^k/2^14>1, in fact y>n for all w≥1. The required dyadic terminal conditions prescribe a square residue 1 mod 8 for w², so there are infinitely many lifts at each even k here.

Use E(z)=2z and O(z)=(2z−1)/3. The actual arrival at y was by halving, so a fresh reverse arm starts O. With reverse length L and h occurrences of O, write the candidate as (2^L 3^k w²−B)/(2^14·3^h), starting at B=1 before any reverse steps. In the enumeration, E doubles B; O changes B to 2B+2^14·3^h. When h+1≤24, legality of the next O forces that last expression to be divisible by 3^(h+1), independently of w and k. For h≥24, the replay allows both letters, even if some paths are impossible. This is an overcount, which is safe for an exclusion.

A word can be omitted for all even k≥24 if at k=24 its coefficient of w² is at least 2^24 and its value at w²=1 is at least 2^24−1. Both inequalities then hold at every larger k: the coefficient divided by 2^k increases as (3/2)^k, while B is unchanged. For L≥3 the output modulo 8 of any legal word is independent of its landing, because its affine expression in y has slope 2^L/3^h. Thus a representative terminal landing at k=24, w=5393 is sufficient for L<14; for L≥14 the replay gets the same residue by evaluating after cancelling 2^14 and inverting the remaining odd denominator mod 8. The length-one O gives 3 mod 4, and both length-two continuations OE and OO fail modulo 8 on an odd landing (6 and 7 respectively).

The only word surviving height and mod 8 through length 50 is OEO. For k=24 this really gives a smaller ordinary rival, but the square condition is impossible: writing its source as v² gives
```
(3^((k−2)/2)w)² − 2(32v)² = 1593 = 27·59.
```
The quadratic form X²−2Y² has even 3-adic valuation whenever its value is nonzero: if 3 divides it, both X and Y are divisible by 3. So valuations 1 and 3 are impossible. This veto applies at every even k in the claim.

```js
const t=16384n,a=3n**24n,b0=2n**24n,w=5393n;
if((a*w*w-1n)%(2n*t)!==t)throw Error("terminal test");
const cut=50, counts=Array(cut+1).fill(0), hit=[];
function go(A,B,P,h,L,s){
  let N=t*P; counts[L]++;
  if(L>=3 && (A<b0*N || A-B<N*(b0-1n))){
    if(L<14 && (A*w*w-B)%N!==0n)throw Error("short-word integrality");
    if(L>=14 && (A%t!==0n || B%t!==0n))throw Error("carry");
    let z=L<14?(A*w*w-B)/N:((A/t)*w*w-B/t)*(P%8n);
    if([0n,1n,4n].includes((z%8n+8n)%8n))hit.push(s);
  }
  if(L===cut)return;
  go(2n*A,2n*B,P,h,L+1,s+"E");
  if(h>=24 || (2n*B+N)%(3n*P)===0n)
    go(2n*A,2n*B+N,3n*P,h+1,L+1,s+"O");
}
go(2n*a,2n+t,3n,1,1,"O");
if(counts[50]!==1115539 || hit.join()!=="OEO")throw Error("census");
```
