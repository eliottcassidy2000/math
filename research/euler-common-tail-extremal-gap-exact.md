# The second-largest common-tail count at each composition

For fixed o,z≥2, o+z=n, the [common-tail maximum](https://github.com/eliottcassidy2000/math/blob/8d8e55ea65f2ddfb0d257989abd4b8b897381b57/research/chan-pak-two-back-edges-shared-endpoint-exact-seven-lane.md) is attained at 1^o0^z. The unique runner-up word is
```
1^(o−1) 01 0^(z−1),
```
and its count is smaller by exactly **2^(o−1)+2^(z−1)−2**. This gives a genuine empty interval in the fixed-composition spectrum immediately below its maximum, as well as the attaining word at the lower endpoint.

Every nonmaximal word has a strictly increasing chain of adjacent 01→10 switches to the maximum, because each switch increases the count. The penultimate word must come from a single inverse switch of the maximum, and that word is unique: there is just one boundary 10 in the maximum. Therefore every nonmaximal word other than the stated runner-up is strictly below it.

For the exact difference use the [marked binary reader](https://github.com/eliottcassidy2000/math/blob/1d76e28af96610f7ce5a7f4a13278c54cf462445/research/chan-pak-exact-target-inversion-by-reversed-suffix.md): starting from g=1, each zero adds the numeric earlier prefix plus its last bit. The two swapped sites contribute an increase of 2^(o−1) in going from runner-up to maximum. At the first later zero the larger numeric prefix and the preceding-bit change cancel; at the remaining z−2 zeros their increments are 2,4,...,2^(z−2). This adds 2^(z−1)−2. The formula includes z=2, when that latter sum is empty.

In particular, for n=2m and m≥4 the global runner-up is **not** a swap in the balanced extremizer. Changing the composition from (m,m) to (m−1,m+1) loses only 2^(m−1), whereas the balanced swap loses 2^m−2. All other compositions have strictly smaller maxima than the adjacent ones. Thus the global second-highest count is 2^(2m)−5·2^(m−1)+3, attained by exactly the two unbalanced sorted words. For n=2m+1 and m≥3 the two balanced compositions give equal maxima. Their runner-ups lose 3·2^(m−1)−2, whereas the next compositions (m−1,m+2) or its reverse lose 3·2^(m−1). Therefore the global runner-up in odd length instead comes from exactly the two one-swap balanced words. The endpoint cases with one mark or one unmarked predecessor satisfy the same comparison directly from their count 2^(n−1)+1.

This is a spectrum result only for the one-vertex common-tail construction. It does not imply a missing count among all strong tournaments.
