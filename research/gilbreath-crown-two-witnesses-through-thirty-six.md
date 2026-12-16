# Two-witness crown cost is exactly ten through 36 pairs

The [nine-bit mixed-weight closure](https://github.com/eliottcassidy2000/math/blob/ff249e887fd781935c0b206fa8ae1ec9ab691304/research/gilbreath-crown-two-witnesses-sharp-nine-bit-capacity.md) gives the lower bound of ten cuts for every m>=19. Here is an explicit size-36 ten-bit bank; each mask has weight five, and each pair meets in at most three:

    31,964,930,913,842,865,790,781,713,684,752,647,666,614,604,595,565,824,555,488,466,421,412,395,372,345,327,307,302,227,213,206,185,182,122,109

This matches the constant-weight parameters A(10,4,5)=36 listed in [Brouwer's table](https://aeb.win.tue.nl/codes/Andw.html#d4); the mask list makes the upper bound on the required number of cuts self-contained. Restriction proves k(m,2)=10 for 19<=m<=36. This does not bound a ten-bit bank with mixed weights above 36.

The one-witness costs on the same interval are 6 for m=19,20; 7 for m=21 through 35; and 8 for m=36, by the maximum central antichain sizes 20,35,70 on 6,7,8 coordinates. Both statements concern only the disjoint-tile compiler.

```js
const B=[31,964,930,913,842,865,790,781,713,684,752,647,666,614,604,595,565,824,555,488,466,421,412,395,372,345,327,307,302,227,213,206,185,182,122,109];
const wt=x=>x.toString(2).replace(/0/g,"").length;
if(new Set(B).size!==36||B.some(x=>x>=1024||wt(x)!==5||B.some(y=>x!==y&&wt(x&~y)<2)))throw Error("bank");
```
