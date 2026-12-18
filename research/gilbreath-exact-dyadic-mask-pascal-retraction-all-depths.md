# The (3,1) Gilbreath test is an exact Pascal retraction at every dyadic depth

Let w be a nonzero binary block of length L=2^k. Write W(X)=sum w_j X^j over F₂, s=min{j:w_j=1}, r=ord_(X+1) W. Apply L adjacent absolute-difference steps to the length-2L tape (3w,w). The entire output block, with its nonzero values divided by 2, is **exactly**
```text
X^s (1+X)^r  in F₂[X].
```
Thus the passing masks are precisely the scalar Pascal masks at **every** dyadic length, not just lengths at most 16. In particular the earlier [binary census](https://github.com/eliottcassidy2000/math/commit/835a1fe8f0cbf8e13b7bf24437a9b5024cc07f8d) is a literal retraction: the test sends every nonzero input to one of L(L+1)/2 fixed points. The [weighted finite-bank result](https://github.com/eliottcassidy2000/math/commit/e54ddf85f2786a12e3a00a5013b6760bfe1a6038) is not needed for the equal-height case.

## Proof: pin the boundary that only sees 1 and 2

Use the backward update `U a(y)=|a(y)−a(y−1)|`, so the forward L-step output at j is the backward output at y=L+j. Extend the tape periodically in both directions, with height 3 on the left and height 1 on the right. Put the division at **b=L+s**, not at the nominal block seam L; the intervening cells all start at zero, so this does not change the input on the observed two blocks.

On the left, the backward update always stays in the pure {0,3} system. At the actual cut b, the cell starts at 1 and can only see a left neighbor equal to 0 or 3. The two updates there are the identity and the exchange 1 ↔ 2. Hence the boundary never leaves {1,2}. Every cell strictly to the right stays in {0,1,2} by induction. In particular an odd cell on the left has height 3, and an odd cell on the right has height exactly 1.

The parity tape is globally periodic because both multipliers are odd. The backward update on this tape is multiplication by 1+X in F₂[X]/(X^L−1), a ring with X^L−1=(1+X)^L. At time L−r−1 the parity class is (1+X)^(L−1): multiplying a unit by this last nonzero power gives precisely that power. Its coefficients are **all ones**. The actual height row is therefore a single step, height 3 to the left of b and height 1 on and to the right of b. The next backward difference gives a single spike of height 2 at b. The remaining r rows are exactly the binary Pascal stencil times 2 on that spike. Returning to the forward register subtracts L from the address, giving the formula. Since r≤deg(W)−s, the whole pattern fits in the output block.

The fixed points are precisely the masks already known to commute with block dilation on all nonnegative tapes: the earlier [zero-insertion law](https://github.com/eliottcassidy2000/math/commit/96ad7679b37cf0d08e41ef25e0a4f092ab829db7) realizes each such Pascal row as a shift of an iterate on disjoint source cones. The proof above establishes necessity with a single height pair, for every depth. The pulse location s preserves the first occupied address, and its residual run r preserves the exact nilpotent order. For example a mask with two ones separated by d is sent to two ones separated by 2^v₂(d).

## Converse view, exact fibers, and composition

Reversal turns the (3,1) test into (1,3). It retains the same Pascal order r but anchors the *right* endpoint of the input: writing d=deg W, the output polynomial is X^(d−r)(1+X)^r. Thus the left and right views agree exactly on genuine Pascal masks. The displacement of their stamps is d−s−r, an exact measure of the width discarded by either retraction.

For a fixed output X^s(1+X)^r, every input is uniquely X^s(1+X)^r V with deg V≤n=L−1−s−r and V(0)=V(1)=1. The fiber therefore has size 1 if n=0 and 2^(n−1) if n≥1; in the latter case it is an affine Boolean cube, with the parity of the n trailing coefficients fixed.

If the fine block has dyadic length M, nesting a coarse mask W with a fine mask V corresponds to W(X^M)V(X). Both marks concatenate: (s,r)=(M s_W+s_V, M r_W+r_V), since (1+X^M)=(1+X)^M. The exact nonlinear retraction consequently commutes with tensoring these dyadic block masks even though adjacent absolute differences are not additive. This is a literal radix gluing law for the two retained reports.

## Unbounded weights: a complete two-spike classification

Even with arbitrary nonnegative integer heights, when a universal mask has at most two nonzero cells its nonzero heights are equal. The same proof gives a weaker ordering constraint on any universal weighted mask: the first nonzero height is at least the second, and the last at least the penultimate.

To see this, apply the one-block pulse test with zero blocks both sides and use the backward orientation. Let the first two occupied cells be at 0,d with heights a,b and d<L. Before the y=d cell the entire relevant row is a binary Pascal stencil times a. The cell y=d is therefore updated by either the identity or x -> |x−a|; the latter applies at least at time d−1 when the leftmost pulse reaches d−1. If b>a the very first such update strictly decreases it, and it never gets back to b: while above a it keeps decreasing, and [0,a] is invariant. A universal mask must have its original height b at y=d after L backward steps. This forces b≤a. Reflect the mask to get the other edge ordering. In the two-spike case both inequalities force equality, and the retraction theorem forces d to be a power of two. As in the archived classification, a nonzero universal integer mask first forces dyadic L by reducing a primitive mask modulo 2 and canceling it against the Pascal polynomial.

The links to the [ordered gap deck](https://github.com/eliottcassidy2000/abstract-structures/blob/75d6a673fcd22d55d1a090eff1eed7fba3497131/abstract-concepts/gilbreath-ordered-gap-deck-exact-pascal-observer.md), [toothpick numeration](https://github.com/eliottcassidy2000/math/commit/729c2a8c96ba5f41c4373ef3dc72f35ec436ed15), and the [pinned Petersen drawing](https://github.com/eliottcassidy2000/math/commit/938d6e7f420afaf8b072d0ab77801532c83df73b) are operational: the coarse parity loses the physical phase, but an invariant at one named boundary lifts it exactly at the one time it matters. This does not assert that prime gaps repeat a fixed binary mask or settle the prime wall.

## Replay

```js
function replay(w) {
  const L=w.length,s=w.indexOf(1);
  if(s<0)return;
  let p=w.slice(),t=0;
  while(p.some(Boolean)){
    p=p.map((v,i)=>v^p[(i+L-1)%L]); t++;
  }
  const r=L-t;
  let x=Uint8Array.from(w.map(j=>3*j).concat(w));
  for(let n=x.length-1;n>=L;n--)
    for(let i=0;i<n;i++)x[i]=Math.abs(x[i]-x[i+1]);
  for(let i=0;i<L;i++){
    const j=i-s,ex=j>=0&&j<=r&&(j&r)===j?2:0;
    if(x[i]!==ex)throw Error("retraction");
  }
}
for(const L of [1,2,4,8,16])
  for(let m=1;m<2**L;m++)
    replay(Array.from({length:L},(_,j)=>m>>j&1));
```
