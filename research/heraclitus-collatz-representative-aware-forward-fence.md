# The Collatz post-crossing fence can use the residue representative

This sharpens the [joint affine envelope](https://github.com/eliottcassidy2000/math/blob/8ab5f9f36cd815f5dc6f61ea4cc2b40de13221e5/research/collatz-joint-forward-envelope-optimal-menu-exponential-tail.md) by using the arithmetic progression on which each affine formula is valid, not by enlarging the ternary menu. Write the shortcut map T(y)=y/2 for even y and (3y+1)/2 otherwise. Assume y=n+δ, 0≤δ≤K, and n>8K+1. Then 9n>8y+1. Thus any continuation with 9T^j(y)≤8y+1 is a valid strict descent below n. The earlier continuous envelope demanded both 9A≤8 and A+B/5≤1 for T^j(y)=Ay+B, independent of the least possible y in a word.

## Exact results

At depth 26, exactly **65,985,425 of 67,108,864** cylinders admit a prefix of slope below 8/9, and **every positive representative** of every one of these cylinders satisfies the displayed 9T^j(y)≤8y+1 test for some such prefix. This covers about **98.326%** forward-only, versus the prior continuous-envelope 98.0557%, and lowers the fence from n>8K+5 to n>8K+1. At depth 24 the count is 16,465,862 of 16,777,216. Replacing +1 by 0 in the depth-24 affine receipt fails only at the representative y=1, not its full cylinder (all its larger representatives work). At depth 7 the count is 115/128. This is a forward certificate under the stated fence, not actual classification of every possible (n,y). A cylinder without a slope <8/9 cannot guarantee this test for arbitrarily large representatives.

For a depth-j class let d=2^j, h=3^s, y0 its least positive representative and b=T^j(y0). The affine numerator correction is C=bd−hy0. When D=8d−9h>0, the receipt passes exactly for y≥ceil((9C−d)/D). Keep the smallest threshold over all prefixes on a branch. Splitting sends y0 to y0 or y0+d and the corresponding state b to b or b+h. This gives exact parity refinement and transports every previously found receipt, even if it did not hold at the old representative. The code below certifies hitting the *whole* cylinder rather than testing many consecutive integers.

## Sharp exponential scale of the slope-only obstruction

Let H_t be the number of words never falling below slope 8/9 through t, and α=log(2)/log(3), Dα=α log(2α)+(1−α)log(2(1−α)). Then `t^(-3/2) exp(-t Dα) ≪ H_t/2^t ≪ t^(-1/2) exp(-t Dα)`, so its limiting exponential rate is exactly Dα. The upper bound follows from the terminal count s≥αt+log(8/9)/log(3), Stirling's formula, and the geometric binomial tail. For the lower bound choose exactly ceil(αt) odds. The logarithmic increments have nonnegative total; rotating just after a minimum partial sum gives a word all of whose partial sums are nonnegative, including across the wrap. Each rotation class has at most t words and contains a survivor. Stirling gives the claim. This rate is for the slope-only Haar obstruction, not an all-depth assertion eliminating finite-height exceptions or positive integers with exceptional tails.

## Replay (JavaScript, exact integers)

```js
function scan(L,k) {
let full=0,asym=0,partial=0,none=0,checks=0,witness=[];
function f(t,d,h,y,b,cap) { checks++;
 const D=8n*d-9n*h;
 if(D>0n){const C=b*d-h*y, z=9n*C-BigInt(k)*d, a=z<=0n?0n:(z+D-1n)/D; if(cap===null||a<cap)cap=a;}
 if(cap!==null&&y>=cap){full+=2**(L-t);asym+=2**(L-t);return;}
 if(t===L){if(cap!==null){asym++;partial++;if(witness.length<15)witness.push([Number(y),Number(cap)]);}else none++;return;}
 for(const j of [0n,1n]){const B=b+j*h,odd=B%2n;f(t+1,2n*d,odd?3n*h:h,y+j*d,odd?(3n*B+1n)/2n:B/2n,cap);}
}
f(0,1n,1n,1n,1n,null);return {L,k,full,asym,partial,none,checks,witness};}
for (const [L,k,target,none,partial] of [
  [7,1,115,13,0],[24,0,16465861,311354,1],
  [24,1,16465862,311354,0],[26,1,65985425,1123439,0]
]) {
  const v=scan(L,k);
  if(v.full!==target || v.none!==none || v.partial!==partial ||
     v.full+v.none+v.partial!==2**L || (partial && v.witness[0][0]!==1))
    throw Error(JSON.stringify(v));
}
```
