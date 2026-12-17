# Minimum ten-column ladder closure of the loaded Mondrian clause

The [107,046-piece closure](https://github.com/eliottcassidy2000/math/blob/596d9d4ae44aa1fef60d7a3e004b4cb49a5180b4/research/mondrian-loaded-exact-one-closed-square-by-vertical-padding.md) fixes the 2,945-piece loaded clause and closes it using ten rectangular columns, each filled by an affinely scaled one-strip ladder with at least 42 pieces. Keeping exactly this placement and filler model, the least achievable total is **105,481**.

Use the upper cut H=1207 as before, but raise the lower cut from −161 to **−141**. The six top filler counts remain (9657,44889,35244,77,116,97). The bottom counts become (42,6012,3864,2538), and the new overall width and height are 313/4 and 1348. The collision-free orientation mask is 189. After the common horizontal stretch 5392/313, every tile is still noncongruent. A common integer dilation clears the rational coordinates. The core and its prescribed marked loads are not altered, so the loaded clause retains its local semantics.

**Minimality within the stated model.** The four bottom level constraints require L≡27 mod 4; the 1/4-wide first bottom column needs at least 42 pieces, forcing L≤27−168=−141. On top, the 39-wide and fractional-width columns impose the exact simultaneous integer area constraints. Even allowing a rational H, the widths 1/15, 1/10 and 1/12 force H to be an integer satisfying H≡7 mod 60. The width 111/13 or 396/13 also forces H≡11 mod 13. Together H≡427 mod 780. At H=427 the 1/15-wide column has only 25 pieces; all smaller solutions fail the same test. Hence the first eligible upper cut is 1207. The box area grows with the vertical distance, so no other cuts meeting these ten ladder constraints can improve the count. This is not a lower bound for different filler profiles or for other gate constructions.

**Replay.** In the linked closure proof keep the entire certificate and replace its final check with:
~~~js
const result=filler(1207,-141);
if(result.bits!==189||result.area!==105481||
   result.fillers.reduce((a,[k])=>a+k,0)!==102536)throw Error('square reconstruction');
~~~
It computes six constraints, all singly excluding discarded choices: (0,0),(2,0),(3,0),(4,0),(5,0),(7,0). There are no residual cross-column constraints in this modular certificate. Thus any orientation mask including these six forced flips also works (16 masks). This controls a fixed closure and does not address global bit sharing or prove P=NP.
