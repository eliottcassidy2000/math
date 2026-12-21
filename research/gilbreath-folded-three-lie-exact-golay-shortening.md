# Three unknown wrong reads: exact at all six late folded depths

Use the [optimal clean XOR banks](https://github.com/eliottcassidy2000/math/blob/30dc391cfd597037512c9c86b2ae45e080dcc773/research/gilbreath-folded-wheel-optimal-actual-word-xor-banks.md), with actual language sizes 105,58,28,20,6,2 at rows 140,145,150,155,160,165. Correcting three unknown wrong answers requires distance seven. The exact physical read costs are **18,17,15,15,13,7**, respectively. The sharp lower bounds use A(n,7)=A(n+1,8) and the entries A(18,8)=64, A(17,8)=36, A(15,8)=16 and A(14,8)=8, A(13,8)=4 from [Brouwer's short-code table](https://aeb.win.tue.nl/codes/binary-1.html). Two distinct words require at least seven reads directly.

**Rows 140 and 145.** Shorten the Golay [23,12,7] code by 5 and 6 coordinates, respectively, and compose with the clean XOR banks. To reproduce the codes, enumerate the words XORing polynomial 0xae3 shifted by 0,...,11. Restrict the lowest j bits to zero and delete them. At j=5,6, enumeration gives respectively 128 and 64 words, each minimum nonzero weight seven.

**Rows 150 and 155.** Use the 15-bit code obtained by evaluating all affine linear functions on F₂⁴ and deleting one point. Nonzero nonconstant affine words have length-16 weight eight; puncturing leaves weight seven or eight. Constant one becomes weight fifteen. This is a dimension-five outer linear code matching the five-bit clean bank.

**Row 160.** In the affine function code on F₂⁴, impose f(0)=f(e₁)=0, leaving dimension three. Delete those two zero coordinates to get a distance-eight length14 code. Its nonzero words have length14 weight eight, because the deleted bits were zero. Puncture one further coordinate to reach length13 distance at least seven. Hence **13** is exact, since length12 extends to length13 capacity four. 

**Row 165.** Repeat the single distinguishing XOR seven times.

All constructions are fixed linear maps of the clean physical bit banks. Appending total parity and puncturing for the converse gives the exact joint costs for three wrong plus one erased answer, one higher at each depth. For clarity the final three-wrong table is **18,17,15,15,13,7**, and its three-wrong/one-erasure companion is **19,18,16,16,14,8**. No primality observations or infinite renewal are inferred from these coding costs.
