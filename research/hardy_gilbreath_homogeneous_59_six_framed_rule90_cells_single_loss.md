# Six framed Rule 90 cells recover all homogeneous 59-label shapes

[Weil's ten-bit theorem](https://github.com/eliottcassidy2000/math/blob/d015c65da7a987bfc9a3da18dfcba7ec26cd79bf/research/weil_gilbreath_homogeneous_framed_deletion_ten_bits_20261214.md) concerns two contiguous framed packets. If more frames are allowed, the total number of **data** bits has exact minimum **six**, with no checksum. Read the six singleton packets at these zero-based (depth,offset) addresses in the displayed order:
```
(44,2), (22,22), (34,3), (9,3), (45,7), (39,10).
```
One bit may be deleted in at most one packet; a deleted singleton is an empty frame, not an unframed deletion. All six packet positions must remain identifiable, and overhead for those frame boundaries is not counted. The data-word Hamming distance is at least two, so any one empty frame can be filled in uniquely from the 18 possible words. This does not contradict the two-interval optimum or the impossibility when each frame can suffer a deletion.

**Lower bound.** With at most five transmitted data bits, fix any predetermined frame and a predetermined position in it, and delete that bit for every shape. The remaining lengths are then the same for all shapes; even with trusted framing there are at most 2⁴=16 resulting words. They cannot distinguish 18 shapes. This argument applies to any number of predetermined frames or any binary encoding, not only to Rule 90 cells.

**Exact verification.** The pair-distance counts at distances 2 through 6 are respectively 74, 11, 59, 6, 3. The following uses the [pinned shape enumerator](https://github.com/eliottcassidy2000/math/blob/b5374810e8920e5149e7a96c9464f549cf8cf60b/research/replay_gilbreath_cap14_tap_conflict_graph_20261214.js), up to `const S=shapes()`.

```js
const H=shapes()[59].map(w=>w.slice(1).map((v,i)=>(v-w[i])/2)), rows=[H.map(r=>r.map(x=>x&1))];
while(rows.at(-1)[0].length>1)rows.push(rows.at(-1).map(r=>r.slice(1).map((x,i)=>x^r[i])));
const A=[[44,2],[22,22],[34,3],[9,3],[45,7],[39,10]];
const W=H.map((_,i)=>A.map(([d,j])=>rows[d][i][j]).join('')), count=Array(7).fill(0);
for(let i=0;i<W.length;i++)for(let j=0;j<i;j++)count[[...W[i]].filter((x,k)=>x!==W[j][k]).length]++;
if(W.length!==18||count.join()!=='0,0,74,11,59,6,3')throw Error('six-cell distance certificate');
```

This is a framed, finite homogeneous shape bank, not a way to recover unrestricted prime history.

## Related one-flip bracket

With arbitrary singleton placements and no checksum, one unflagged wrong bit can be corrected using the nine coordinates `[[27,19],[41,8],[29,20],[28,9],[56,1],[33,22],[34,17],[45,12],[41,13]]` (order (depth,offset)). The same literal replay with this address array gives minimum pair distance exactly three. Seven bits or fewer cannot work: the 18 radius-one balls would need 18·8>2^7 words already at length seven (padding a shorter valid code by fixed coordinates preserves distance). Thus this observation model has an 8–9 bit bracket for one flip. No nonexistence claim is made at eight.
