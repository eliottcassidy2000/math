# Sixteen is the minimum uniform cone depth for the fixed 15-color-row Gilbreath tail

Fix the exact colored-prefix supports from the [15-row cutoff certificate](https://github.com/eliottcassidy2000/math/blob/ad682fc1ad38ad7ff42b4226a6f17d1e43ef31db/research/gilbreath-sixteen-colored-rows-uncolored-tail-reset.md). That observer uses the prime-11 non-skipping seed and reads no colors after depth 15. In its color-free tail, **uniform cone depth 16 is necessary and sufficient**. A depth-15 tail still permits 2 at the wall of row 26; depth 16 certifies the wall and resets everywhere at row 81.

The lower bound needs just one failed depth. With nested stored supports, a witness for a depth-d cone truncates to a witness for any depth-d' cone, d'≤d: take the actual cut values at its shallower base and retain their computed triangle. By induction row by row, the observer with larger depth therefore only shrinks subsequent supported values, since the larger cone checks membership in its own tighter earlier supports. The depth-15 wall ambiguity also survives every shallower version (unless it already fails earlier). This is an exact sharpness statement for the fixed uncolored-tail observer, not a claim that 15 supplied rows are necessary or that a different propagation method cannot use smaller cones.

Append to the linked standalone replay:
~~~js
const z=tail(R,15,15);
if(z.bad!==26||z.m!==2)throw Error("depth lower bound "+JSON.stringify(z));
~~~
For comparison the first bad row is 16 at depth 2, 17 at depth 4, 21 at depths 6,8,10, and 26 at depths 12 through 15 examined. Applying depth 16 only on the wall and depth 2 elsewhere does not suffice either: it leaves 2 possible at row 32, indicating how stored off-wall support can influence the final check. That variant is obtained by choosing the local depth in the tail's per-cell loop before computing its base row. All results concern the measured finite panel, not the infinite conjecture.