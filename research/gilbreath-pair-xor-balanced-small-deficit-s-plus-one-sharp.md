# The deficit s+1 boundary closes for the three small balanced shores

The [cross-block theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/69de869e8b482229bb00fcf7e08c4aaf9ffcf9c7/abstract-concepts/gilbreath-balanced-pair-bank-cross-block-beyond-boundary.md) gives maximum omissions s(s+1)/2+3 at deficit s+1 for even s≥10. The three smaller unresolved cases are now exact:

| Shore size s | Required distance 3s−5 | Maximum omissions | Minimum reads |
|---:|---:|---:|---:|
| 4 | 7 | 12 | 16 |
| 6 | 13 | 23 | 43 |
| 8 | 19 | 39 | 81 |

The existing construction supplies the lower two omission counts. Here are upper bounds and a witness closing s=8.

At equality in the general upper bound, the two maximum omitted degrees α,β must add to s+3. The maximum-degree vertices form the complete omitted cross block with β vertices on the first shore and α on the second; all are saturated there. Their leftover shore sizes are s−β and s−α, with prescribed degrees α−2 and β−2. The leftovers together have s−3 vertices. Thus whenever a leftover shore is nonempty, its required maximum possible degree is bounded by s−4.

For s=4 no leftover vertex can have a positive degree, since there is only one. But α+β=7 with both ≤4, so the only choices are (3,4) and its reverse. The lone leftover vertex is on the shore of maximum degree four and needs degree two. This is impossible. For s=6 the leftover degrees are at most two. Since α+β=9, some maximum is at least five, and that shore has at least two leftover vertices (the opposite maximum is ≤4). They would need degree at least three, also impossible. Thus each of these small cases misses the general upper bound by at least one, and the previously attained counts are sharp.

For s=8 use α=5, β=6. Omit the saturated K_(6,5), and on the 2-by-3 leftover shores omit every cross edge plus the triangle on the three-vertex shore. The leftover degrees are exactly three and four. This gives 30+6+3=39 omissions. Every mixed two-vertex cut loses at most nine, so it retains at least 19 edges. For a larger relevant cut choose its smaller side of even size q=4,6,8. When q=4 or 6, max omitted degree six gives retained size at least q(16−q−6)≥24. When q=8, even deleting all 39 omitted edges from the complete cut leaves 25≥19. That proves validity without replay. The result concerns the fixed pair-XOR model, not prime realization.
