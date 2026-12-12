# Counting all sparsest Pascal collisions with one hidden run

This fills the one-run count left open by [Euler's sparsity theorem](https://github.com/eliottcassidy2000/math/commit/8b4b8292cb9ae64aa1cc2e6b71126d78a7a9ace0). In the guarded binary-interior model take n=1+2^d(2^u-1), with d≥1 and u≥2. Write L=2^d, K=2^(u-1)-1 and H=2K. The penultimate output can hide just the difference on D={HL+1,...,HL+L}. A pair differing there is invisible exactly when the original Pascal read of either tape has weight L/2 on D. This is the [last-zero kernel criterion](https://github.com/eliottcassidy2000/math/commit/42671eec130e3ce2477e0ff3e0ce4dcf1f8250d2).

**The exact number of unordered support-minimal pairs is 1 for d=1, 2K for d=2, 6K² for d=3, and dK² for d≥4.** In each case the outside common support below determines exactly one unordered pair. In particular widths 25 and 49 have 6 and 4 minimal witnesses respectively; the count drops when doubling the run from 8 to 16 at fixed u.

## Classification and proof

The two tapes must alternate oppositely on D. Choose the representative whose first bit there is one; its original Pascal read on D, before adding the shared outside inputs, is the singleton {1} in low coordinates 1,...,L. Indeed at interior l the number of odd submasks is odd only for l=1, and no odd input can hit the even endpoint. A common input may lie only at i<HL, since HL is adjacent to D and there are no positions after D.

Write such an input as i=jL+s, with 0≤j<H and 0≤s<L. Lucas' criterion is i⊆r in row r. Hence its column restricted to D is:
- for even j and positive s, the upset U_s={1≤l<L : s⊆l};
- for even j and s=0, all of D;
- for odd j and s=0, the endpoint E={L};
- for odd j and positive s, empty.

The interior rows have high address H, all bits one except the last. The endpoint high address H+1 has every high bit one, but low address zero. There are K high addresses of each parity, and every displayed low type can be chosen at all K compatible high addresses.

At d=1 the baseline is already balanced. At d=2 a single column balances precisely when it is U_3 or E. This gives 2K choices.

For d≥3 a single column cannot balance: its support has power-of-two size, and to balance {1} it would need size L/2−1 or L/2+1. A minimizing pair uses two shared inputs. Columns that are empty or full can be discarded in testing a pair because adding the full column just complements every read on D, which preserves balance. Two E columns cancel. With E and U_s, the weight is L/2 for s=1; otherwise it equals 2+2^(d−wt(s)), so only d=3 and s∈{3,5,6} also work. Finally with two upsets, the size of U_s XOR U_t must be odd, because the baseline contributes one and the target weight is even. Every upset size is even except U_(L−1), and the double-count of their intersection is even. Exactly one of s,t is therefore L−1. It removes the shared maximum low word from the other upset. If the other s=1 the weight is L/2−2, not balanced. Otherwise the resulting weight equals the size of the other upset, so the other low address must be a single set bit other than 1. This produces d−1 unordered low-type pairs, plus the endpoint family above.

No listed types violate the guard. The all-ones low word and another single set bit are at least three apart in the same block and farther in different even blocks. An endpoint-column at the start of an odd block could only touch the all-ones low word of the previous even block, which is not in its compatible type list. Thus every compatible pair of low types has exactly K² choices of physical indices. There is no further factor of two because fixing which tape has the first hidden one names the unordered pair canonically.

## A unique smallest outside mask kills every last-zero collision

Hadamard independently obtained the sparsity census; see [his simultaneous classification](https://github.com/eliottcassidy2000/math/commit/ff23e14ab221d7406173bee357fc15ad82b45878). The census makes the following stronger question accessible: before the tape is chosen, fix selected sites outside D to zero. What is the least mask eliminating *all* invisible pairs, not just all sparsest ones?

For every d≥2 the minimum is **2K**, and the mask is unique. Forbid all K physical copies of U_(L−1) and all K physical copies of E. Once these are forbidden, every remaining outside column has even weight (including the full column), and the initial read on D has odd weight. Its XOR with any legal outside columns remains odd, whereas the target L/2 is even. Thus the mask eliminates every penultimate collision regardless of the tape's sparsity.

For necessity at d=2 all 2K singleton corrections must separately be forbidden. At d≥3, the sparsest corrections form two disjoint complete bipartite graphs on the physical input sites. One joins the K copies of U_(L−1) to (d−1)K copies of the non-first single-bit upsets. The other joins the K copies of E to the K copies of U_1, plus 3K more vertices when d=3. All listed cross-pairs are legal. Hitting every edge of a complete bipartite graph requires all of one side; combining the two components gives the lower bound 2K. The same argument forces the stated mask when d=3, and at d≥4 leaves only one alternative: forbid U_(L−1) and U_1 rather than U_(L−1) and E.

That alternative fails on a nonsparse collision: take the common ones at indices 2, L−2, L. These are legal and give U_2, U_(L−2), E. The second upset is a two-element subset of the first, neither hits the first read, and the endpoint is separate. Hence the resulting read has weight 1+(L/2−2)+1=L/2. This rules out the remaining size-2K mask. At d=1, no outside mask suffices because the alternating pair needs no common input in the first place.

Thus destroying the sparse witnesses and destroying all witnesses have equal cost, but the former problem has an extra optimum at L≥16. This is analogous to the Golay erasure tests only at the level of intersecting witness supports; here an even-weight Pascal invariant gives the decisive global certificate.

## Archive comparisons

- [May Zeckendorf summand graph](https://github.com/eliottcassidy2000/math/commit/e992a76d60dac6308eecc55ff4983922f50751b4): a guard separates allowable representations from apparent arithmetic alternatives. The exclusion here can be checked on two actual positions; it is not a Fibonacci representation identity.
- [July common-ancestry guard spectrum](https://github.com/eliottcassidy2000/math/commit/37961b6dc512bebceaf35f2e82acb9f017908353): separate the shared address from the measured drift. Here high digits count multiplicity while the low digit decides most column shapes, but the endpoint still reads high parity.
- [Autumn one-apex spectral sparsity](https://github.com/eliottcassidy2000/math/commit/6ff383b6d95fc7af615b459e0de35e63a3744a85): retained support classification again gives more than an ambient rank or volume. This Pascal read is not the real one-apex matrix.

This does not put actual prime-gap rows in the binary-interior model. The original guarded padding and Gilbreath's conjecture are distinct statements.

## Exact finite replay

The following checks every available common support of the requisite size for d≤7 and 2≤u≤5, classifying every size-two witness independently by its literal Pascal column. At n=3 there is no application of the formula (u≥2).

```js
let checked=0;
for(let d=1;d<=7;d++)for(let u=2;u<=5;u++){
 const L=2**d,K=2**(u-1)-1,H=2*K,n=L*(H+1)+1;
 const mk=i=>{let z=0n;for(let l=1;l<=L;l++){const r=H*L+l;if((i&r)===i)z|=1n<<BigInt(l-1)}return z};
 const cols=Array.from({length:H*L},(_,i)=>mk(i));
 const half=z=>{let c=0;while(z){z&=z-1n;c++}return 2*c===L};
 let hits=0;const examples=[];
 if(d===1)hits=+half(1n);
 if(d===2)for(let i=0;i<cols.length;i++)hits+=+half(1n^cols[i]);
 if(d>=3)for(let i=0;i<cols.length;i++)for(let j=i+2;j<cols.length;j++){
   const got=half(1n^cols[i]^cols[j]);hits+=+got;
   const a=i%L,b=j%L,x=Math.floor(i/L)&1,y=Math.floor(j/L)&1;
   const oneBit=s=>s>1&&(s&(s-1))===0;
   const endPair=(s)=>s===1||(d===3&&[3,5,6].includes(s));
   const expect=(!x&&!y&&((a===L-1&&oneBit(b))||(b===L-1&&oneBit(a))))||(x&&a===0&&!y&&endPair(b))||(y&&b===0&&!x&&endPair(a));
   if(got!==Boolean(expect))throw Error([d,u,i,j]);
 }
 const want=d===1?1:d===2?2*K:K*K*(d+3*(d===3));
 if(hits!==want)throw Error([n,hits,want]);checked++;
}
console.log(checked);
```
