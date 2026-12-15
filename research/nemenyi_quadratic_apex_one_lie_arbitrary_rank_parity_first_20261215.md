# A one-lie quadratic apex probe at arbitrary polar rank

For binary x,y in dimension r≥2, consider Q=x·y or Q=x·y+z with a separate radical bit z. A probe is any linear form; one adversarial reply may be wrong. For the fixed prescribed opening consisting of the r coordinate reads of x and one read of their XOR, the exact worst-case total is
`r+2+max(2,ceil(log2(r+1)))`.
This is also an upper bound without restricting the opening. It does not claim optimality among all adaptive openings. For comparison, the exact fixed-bank cost is `k+s`, where k=2r without z and k=2r+1 with z, and s is least with `k+s ≤ 2^s−1`.

## Strategy

If the opening passes parity, x is correct. Its dot product is now one linear form L in y (plus z, if present). If L is nonzero, query L, L+x₁, L+x₂, undo the known offsets and take a majority. The three forms are distinct and none was read in the opening. If parity fails, the one lie was spent: x equals the reported vector a or differs at exactly one coordinate, depending on whether the wrong reply was the parity or a data bit. Label these r+1 possibilities by 0,1,…,r. A binary digit of the error index is the XOR, relative to a, of those x coordinates whose index has that bit. Determine the index in ceil(log₂(r+1)) clean probes; then read Q as one form. Repeated queries are allowed in the fail branch.

## Sharp lower bound after that opening

A passing transcript with nonzero L leaves a problem with two possible answers and one unspent lie. Two queries cannot suffice: for any one input of each output, take a first report truthful for one, then take a second report truthful for the other. That common transcript is within one lie of both. Thus this branch requires at least three further reads.

On a failed transcript, let j∈{0,…,r} and e₀=0; the true x is a+eⱼ. In the radical case the needed forms on the unconstrained remaining coordinates are bⱼ=(a+eⱼ,1). In the no-radical case use bⱼ=a+eⱼ, choosing a of weight at least four when r≥4. On any branch of the clean continuation, each surviving j has a nonempty affine coset in the remaining coordinates, with the **same** direction kernel for all j. If the rank k of the remaining-coordinate query parts rises, both responses keep every surviving j, because that query takes both values on each coset. If rank does not rise, the adversary can choose an answer keeping at least half the indices. After d probes, this adversary therefore retains at least (r+1)/2^(d−k) indices.

At a constant-output leaf all surviving bⱼ must lie in the k-dimensional row span annihilating the common kernel. These bⱼ are affinely independent, hence at most k+1 lie in any k-dimensional subspace. None is zero, so at k=1 there is at most one. At k=2 there are at most two: in the radical case a sum of three vectors has last bit 1; in the other case a sum of three equaling zero would express a as the sum of at most three coordinate vectors. At k≥3, k+1≤2^(k−1). No leaf with k=0 is possible. Thus (r+1)/2^(d−k)≤2^(k−1), or d≥1+ceil(log₂(r+1)). This matches the clean continuation on the failed branch. For r=2,3 without a radical the passing branch alone supplies the required lower bound.

## Fixed banks

Every nonzero direction in the k relevant coordinates changes Q at some input: a nonzero direction in x,y has nonzero polar action, while a pure z toggle changes Q everywhere. Therefore a fixed linear bank needs distance at least 3 on all nonzero input differences and must have rank k. Radius-one Hamming balls give `2^k(k+s+1)≤2^(k+s)`. Conversely choose k+s distinct nonzero s-bit columns, including the s coordinate vectors, as a parity-check matrix. Its null space has dimension k and distance at least 3. This gives precisely the stated price. Invisible radical directions can be ignored for upper bounds and fixed to zero for lower bounds.

For r=2 without z this recovers the [six adaptive / seven fixed result](https://github.com/eliottcassidy2000/each-problem/blob/974e06ab996ee9ea1b30e05b4f54c118d1b4e13e/gilbreath/quadratic-apex-one-lie-six-adaptive-seven-fixed.md), whose unrestricted adaptive lower bound is independently known. For example at r=8 without z the formula gives 14 adaptive with this opening versus 21 fixed. The [Witt carry seam](https://github.com/eliottcassidy2000/abstract-structures/commit/57be2edb53d5bf5a3ebf4489b4d715c7b1abbe6f) is another quadratic observation; a seam with extra marked parity must use its actual reduced quadratic rank and radical. These are query results on supplied binary cubes, not the price of reconstructing prime gaps or a wall proof.

### Exhaustive strategy replay (r=2,…,7, 829,776 cases)

```js
const xor=v=>{let b=0;while(v){v&=v-1;b^=1;}return b;};
const lg=n=>Math.ceil(Math.log2(n));
function read(r,rad,ask){
 let a=0;for(let i=0;i<r;i++)a|=ask(1<<i)<<i;
 if(ask((1<<r)-1)===xor(a)){
   const L=(a<<r)|(rad<<(2*r));if(!L)return 0;
   const z=ask(L)+(ask(L|1)^(a&1))+(ask(L|2)^((a>>1)&1));
   return z>=2?1:0;
 }
 let j=0;
 for(let b=0;b<lg(r+1);b++){
   let C=0;for(let i=1;i<=r;i++)if((i>>b)&1)C|=1<<(i-1);
   j|=(ask(C)^xor(a&C))<<b;
 }
 if(j)a^=1<<(j-1);
 const L=(a<<r)|(rad<<(2*r));return L?ask(L):0;
}
let cases=0;
for(let r=2;r<=7;r++)for(let rad=0;rad<=1;rad++){
 const cap=r+2+Math.max(2,lg(r+1)), shore=(1<<r)-1;
 for(let x=0;x<1<<(2*r+rad);x++)for(let lie=-1;lie<cap;lie++){
   let n=0;const out=read(r,rad,a=>xor(x&a)^+(n++===lie));
   const f=xor((x&shore)&((x>>r)&shore))^((x>>(2*r))&rad);
   if(n>cap||out!==f)throw Error([r,rad,x,lie,n,out,f]);cases++;
 }
}
console.log({cases});
```
