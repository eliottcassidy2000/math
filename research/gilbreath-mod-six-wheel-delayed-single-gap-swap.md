# Arbitrarily late Gilbreath wall breaks survive the mod-six wheel and full gap histogram

The [arbitrary-delay +4 family](https://github.com/eliottcassidy2000/math/blob/7f9aacfc03ce136180c31fc9979b03d57321978b/research/ramanujan-gilbreath-every-delayed-wall-break-single-four-shock.md) uses a long string of gaps 2, which the mod-3 wheel excludes beyond a bounded length. Here a single +12 correction at the same fixed gap works with alternating gaps 4,2, no new multiple of 2 or 3, and a genuine initial prime segment. Along an arithmetic progression of lengths it is a single swap preserving the endpoints, the whole integer gap histogram and every label modulo 12. Compare the [finite histogram-preserving shock](https://github.com/eliottcassidy2000/abstract-structures/blob/efc149e204bfc7498308821db00e50d272a909b2/concepts/exact-vs-noisy-traces/gilbreath-leading-wall-gap-swap-histogram-obstruction.md) and the [earlier primorial predecessor filter](heraclitus_gilbreath_sparse_dyadic_predecessor_delay_admissible_exact_primorial_20261214.md). The present example uses only the mod-six wheel; it does not pass every higher wheel.

## Construction

Start with the actual consecutive primes through 31. Append n=8k gaps alternating 4,2, starting with 4, then gaps 12 and h=8n+28+δ, where δ=2 if n≡2 mod 3 and 0 otherwise. Increase the first new gap 4 (31→35) to 16. The edited and unedited walls are both 1 through the alternating block and the following gap 12; the final h gives unedited wall 1 and edited wall 3 if δ=0, 5 if δ=2. The number of successful affected appends is exactly n+1. The new labels in the alternating block cycle through residues 1 and 5 mod 6; the edited tail is translated by 12. The final δ rule avoids residue zero mod 3, and even gaps retain oddness.

## Right-edge proof

For a post-label edge row e and next gap g, prepend g and keep taking its absolute difference with each entry of e successively. Directly from the fixed prime prefix, both first eight affected appends have wall 1. At the eighth append their edges are

    (2,2,0^5,U),      (2,2,0^5,V),
    U=(0,0,2,2,2,2,2,2,2,0,1),   V=(12,0,2,2,2,2,2,2,2,0,1).

Before the next gap 4 the header is (2,2), and before the next gap 2 it is (4,2). In both cases folding through the two header entries reaches zero. All padding zeros are then copied and the new prefix has one further zero. The remaining tail consequently applies the same map each step: cumulative absolute differences starting from zero. Under eight such maps U and V both return to themselves and every intermediate last entry is 1. The finite recurrence below checks both eleven-entry tails exactly. Thus at n=8k the common padding length is n−3 and the two tails remain U,V.

Appending 12 produces the respective edges

    (12,10,8^n,6,4,2,0,2,0,2,2,1),
    (12,10,8^(n−2),4,4,2,0,2,0,2,0,2,2,1).

Both have wall 1. Appending h first subtracts 12, 10 and the long string of eights without a sign reversal. The values at the entrance to the displayed fixed tails are respectively 6+δ and 22+δ. The explicit tails produce the claimed walls (1,3) and (1,5).

## Full histogram and endpoints

Restrict n≡16 mod 24, so δ=0 and the last label after h is 1 mod 3. Append an additional donor gap 16. Swap it with the first new gap 4. All shifted labels before the donor differ by 12, the terminal label is restored, and the donor now has length 4. Both terminal labels are 2 mod 3. The edited tape has already broken its wall, and the unedited wall at the donor is still 1: the post-h edge is

    (h,h−12,8n+6,8n−2,...,6,0,4,2,2,0,0,2,0,1),

with the decreasing segment stepping by 8. Start with 16; the first two edge entries leave 4. Each successive pair (x,x−8), down to (14,6), maps 4 back to 4. The fixed tail maps 4 to 1. This proves an unbounded family of swaps with the same gap histogram and every label unchanged modulo 12.

## Replay and limit

```js
const fold=(a,v)=>{const s=[v];for(const x of a)s.push(Math.abs(x-s.at(-1)));return s};
let A=[], p=2;
for(const q of [3,5,7,11,13,17,19,23,29,31]) {
 A=fold(A,q-p); if(A.at(-1)!==1)throw Error(q); p=q;
}
let a=fold(A,4),b=fold(A,16);
for(let n=1;n<=160;n++) {
 if(a.at(-1)!==1||b.at(-1)!==1)throw Error(n);
 if(n%8===0) {
   const delta=n%3===2?2:0,h=8*n+28+delta;
   const c=fold(fold(a,12),h),d=fold(fold(b,12),h);
   if(c.at(-1)!==1||d.at(-1)!==3+delta)throw Error([n,h]);
   if(n%24===16&&fold(c,16).at(-1)!==1)throw Error(["donor",n]);
 }
 a=fold(a,n%2?2:4);b=fold(b,n%2?2:4);
}
const D=x=>fold(x,0).slice(1);
for(const u of [[0,0,2,2,2,2,2,2,2,0,1],[12,0,2,2,2,2,2,2,2,0,1]]) {
 let v=u;for(let j=0;j<8;j++){v=D(v);if(v.at(-1)!==1)throw Error(j)}
 if(String(u)!==String(v))throw Error("period");
}
```

The tapes after 31 are synthetic (the first unedited continuation is 35). A mod-3 exclusion really does rule out the old constant-2 padding; it does not by itself bound the first-hit time, even when combined with the entire unordered gap histogram and mod-12 labels. The alternating 4,2 block hits forbidden residues modulo 5 at long lengths, so the primorial-wheel and genuine prime questions remain separate.
