# The fixed minus seam gains exactly two reverse levels in three bands

Keep the [unique two-band minus-rail seam through depth three](https://github.com/eliottcassidy2000/math/blob/a269ae88d8962969483ea55b74d35f51746b3bcb/research/weil-collatz-two-band-every-join-sharp-signed-depth.md), including its original levels in [M,4M). Thus M≡5 mod 36, the common site is (3M−1)/2, and at depth three

    L=(32M+11)/9,   R=(16M+1)/9,   L=2R+1.

Allow further ancestors in [M,WM), with 4≤W≤256/27. The unique pair extends through depth 3+r, for r≥1, iff

    3^(r+2) divides 8M+5,   and   (32M+20)4^r < (WM+1)9·3^r.

In particular the sharp depth is 3 at width 4, 5 at width 8, and 6 at width 9. The budgets still differ by five. This is a theorem about extensions of the fixed minus seam, not a classification of seams first formed in the wider window.

## Proof

A predecessor of x is (2^a x+1)/3, and a divisible-by-three target has no predecessor. If R=0 or 1 mod 3, one of L,R is divisible by 3. Otherwise both are 2 mod 3, so both exponents must be even. Any exponent at least four gives a predecessor above (16/3)R > 256M/27, outside the window. Thus both sides must use f(x)=(4x+1)/3. This preserves L=2R+1 and gives f(x)+1=(4/3)(x+1). In subsequent rounds both increase, so the same exclusion of exponent four holds. For r rounds the integrality condition is 3^r dividing R+1=2(8M+5)/9. All resulting predecessors are odd and their indicated halving exponent is exact. The new left endpoint is the maximum and already exceeds the old maximum 4M−1 at r=1. Its strict upper bound is exactly the displayed width inequality. Each added reverse level contributes two halvings to each arm, hence never repays the old five-halving disparity.

The asymptotically sharp widths for depths 4,5,6 are 128/27,512/81,2048/243. The congruence allows an unbounded arithmetic progression at each depth, and the finite-height correction is strictly positive. Explicit paired endpoints:

    M=77:  depth 4, endpoints 367 and 183.
    M=293: depth 5, endpoints 1855 and 927.
    M=941: depth 6, endpoints 7935 and 3967.

The left arm leaves the original two-band window on the first new step and never re-enters. At depth four the right is still inside. Hence exactly one vertex outside the old window suffices for depth four and never suffices for depth five, when extending the fixed depth-three seam in the stated width range.

The relevant archive mechanism is the [marked seam count](https://github.com/eliottcassidy2000/math/blob/651440acfe32f4933195774c92c9e1b22ca7cdf3/research/collatz-marked-band-seam-exact-count-quasiperiod.md): preserve the shared affine relation before counting independently. Increasing width here creates legal ancestors but cannot alter the budget disparity.

## Exact replay

```js
const F=(x,a)=>{const u=(2**a*x+1)/3;return Number.isInteger(u)&&u%2===1?u:null;};
let ch=0;
for(let M=5;M<20000;M+=36)for(const W of [4,8,9]){
 let states=[[(32*M+11)/9,(16*M+1)/9]],r=0;
 while(states.length&&r<5){
   const next=[];
   for(const [a,b] of states)for(let x=1;x<=8;x++)for(let y=1;y<=8;y++){
     const u=F(a,x),v=F(b,y);
     if(u>=M&&u<W*M&&v>=M&&v<W*M)next.push([u,v]);
   }
   if(!next.length)break;
   states=next;r++;
 }
 let expect=0;
 for(let j=1;j<=3;j++)if((8*M+5)%3**(j+2)===0 &&
    (32*M+20)*4**j-9*3**j<W*M*9*3**j)expect=j;
 if(r!==expect)throw Error([M,W,r,expect]);
 ch++;
}
if(ch!==1668)throw Error(ch);
```
