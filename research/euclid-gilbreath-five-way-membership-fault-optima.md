# Five-way primitive reads: exact fault budgets

Apply [Euler's named membership reads](https://github.com/eliottcassidy2000/math/blob/0f4040eb0380580c7c8065821f054d59b2b7bd9f/research/euler-wheel1155-five-way-shared-wheel-vs-adjacency.md) to the [same marked-history lift](https://github.com/eliottcassidy2000/math/blob/41798a36bd115d63ba108decfa078bf44ab8dafa/research/hadamard-gilbreath-wheel1155-five-way-common-prime-history.md). The five candidates share the old history, so it adds no information-bearing coordinate. The three nonconstant membership types, up to complementation, are
```
X: 6,10
Y: 48,52
Z: 18,28,42,46,60,70.
```
The four product paths have arbitrary X,Y and Z=0; the bypass has Z=1 with the same X,Y as one of the four. Complement either corner coordinate if needed so that the duplicated corner is 000. Then each of 100,010,001 occurs, and the fifth word is 110.

## Fixed banks

With at most c reads of any physical offset and target Hamming distance D, the exact minimum is **3D** if D≤2c, and impossible otherwise. Each of the three neighbors of 000 differs in just its own type, so each type needs D reads. This is sufficient since every word pair differs on at least one type. Every optimum picks D independently from each type with its per-offset cap, so the exact number of optimum multisets is
```
([z^D](1+z+...+z^c)^2)^2 · [z^D](1+z+...+z^c)^6 .
```
With no rereading there are 15 minimum one-erasure banks of six reads, and no bank can correct one wrong read. With arbitrary rereading, t wrong and e flagged erasures require distance 2t+e+1 in the fixed model.

## Adaptive banks

With unlimited rereads and at most t wrong replies the exact worst-case budget is **4t+3**. For the upper bound, certify each of X,Y,Z in turn: with r lies still possible, query that type until one answer has appeared r+1 times. The minority replies are then known to have been wrong, so subtract their number from r. Over three types the majority replies cost at most 3(t+1), and total minority replies at most t. This gives 4t+3.

For necessity, consider the all-zero transcript. Any correct protocol must bring every type to t+1 reads, or its single-flip neighbor remains possible. At the instant the last type would first reach t+1, switch its reply to one and continue that type with ones until it has had t ones. Continue answering zero on the other types. At the switch, the other two types already used at least 2(t+1) reads. The last type initially had t zeros; once it has t ones, the center and its single-flip neighbor still both fit the transcript, including every answer outside that type. So this branch takes at least 2t+1 reads of the last type, totaling 4t+3. For t=0 the same result follows from the three distances from the center.

With no rereads, a single wrong reply is impossible even adaptively: answer truthfully on the positions where 000 and one of its coordinate neighbors agree, and split the two differing sites one each. But one **flagged erasure** costs exactly four adaptive reads instead of six: run a clean depth-three decision tree, replacing the one erased answer with another offset of the same type. An erased first answer leaves five candidates and forces three further bits.

These are information limits for the five candidate paths. They do not supply the membership reads from an unconditioned prime tape, nor prove adjacency.
