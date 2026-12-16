# Equal Hamming metrics, unequal once-only read costs

**FINITE-EXACT**, and not a claim about an actual prime packet. Extend the [center-versus-rivals flag abstraction](https://github.com/eliottcassidy2000/math/blob/add54c75c7f6fc5643f43787a1ccfb4b72ab668f/research/gilbreath-centered-two-rival-false-flags-closed-form.md) and the [full sunflower formula](https://github.com/eliottcassidy2000/math/blob/0f6841ffb470bff853636ee1ef54ba03bbcde063/research/weil-centered-sunflower-lie-game-exact-read-cost.md) to a hostile case where a flag can distinguish the center from exactly two of three rivals.

There are four words. The center is all zero. List the support of each physical coordinate as a mask over the three rivals. Consider:

| Bank | Coordinate masks | Fixed, one lie | Adaptive, one lie |
|---|---|---:|---:|
| A | 1,1,2,2,4,4,7 | 7 | 7 |
| B | 0,1,2,3,4,5,6 | 6 | 5 |

Both banks have seven physical coordinates. The ordered four-word Hamming metric is identical: each rival is distance 3 from center, and rival pairs are distance 4. Both have exactly the same three conflicting pairs, forming a star. Only the distribution of which rival pairs share a read has changed. The passage replaces the full three-rival contact and one singleton of each type by the three pair contacts and one constant. This preserves first and second incidence marginals but not the third. It changes not just the costs but whether feedback saves anything.

Fixed decoders have to read the full support of each rival, because each such support has size exactly three. In bank A their union is all seven flags; in B their union omits the constant. The adaptive bounds follow from the following exact calculation. Normalize answers so that C reports zero. Each call retains a distinct unused-coordinate stock and the remaining lies of each word. A terminal result is valid exactly if C is excluded or all rivals are excluded. At every nonterminal node the reader chooses a coordinate and the adversary chooses the worse answer. This supplies lower as well as upper bounds, includes physically repeated types, and makes no reduction to recovering all four words.

```js
function depth(M) {
  const cache=new Map();
  function go(U, H) {
    if (H[0]<0 || H.slice(1).every(x=>x<0)) return 0;
    const key=U+"/"+H.join();
    if(cache.has(key)) return cache.get(key);
    let best=Infinity;
    for(let i=0;i<M.length;i++) if(U>>i&1) {
      const bit=[0, M[i]&1, M[i]>>1&1, M[i]>>2&1];
      const child=r=>go(U^(1<<i), H.map((h,j)=>h-Number(bit[j]!==r)));
      best=Math.min(best,1+Math.max(child(0),child(1)));
    }
    cache.set(key,best);
    return best;
  }
  return go((1<<M.length)-1,[1,1,1,1]);
}
if(depth([1,1,2,2,4,4,7])!==7 || depth([0,1,2,3,4,5,6])!==5)
  throw Error("unequal costs");
```

This is distinct from the earlier failure of pairwise intersections to determine a multiway ball intersection: here **all minimal conflicts really are pairs**. It is the cut representation of the metric, not the conflict graph or the abstract distance values, that one must retain. The concrete next test for a larger shift-15 bank is to price a move preserving all conflict distances while exchanging a triple contact for three pair contacts.
