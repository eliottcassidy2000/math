# A square next halving gives a word-free split-norm bound

This answers the [terminal-odd split-norm question](https://github.com/eliottcassidy2000/math/blob/d6b0d1a6ab8b7972861dda63c43235cda675633d/research/ramanujan-collatz-terminal-odd-split-norm-length-floor.md) for a different mark. At a cooling landing y whose **next halving** is a positive square, write y=2d². The named incoming edge at y was even. For the 3n−1 shortcut rail there is **no fresh arm at all** to this marked y. For the 3n+1 rail a split-norm fresh square rival at y has a reverse budget that grows at least logarithmically in d, independently of how y was reached. This does not require a square chord or a Pell classification.

## Minus rail: one residue blocks the incoming edge

The minus odd inverse at y is (2y+1)/3. At y=2d² its numerator is 4d²+1, which is 1 or 2 modulo 3 and never zero. Thus the even predecessor is the only predecessor, and the edge condition forbids any fresh meeting there. This does not veto a square first drop approached by a different marked path or a meeting at a different address.

## Plus rail: an integer factor gap

On the plus rail let h be the number of reversed shortcuts, j the number of odd inverses. The positive source x, when the reverse word is legal, satisfies
```
3^j x = 2^(h+1)d² − b.
```
Start b=0. E changes b to 2b, while O changes b to 2b+3^j using the old count j. Freshness forces at least one O, so b>0. Moving an O left across an E increases b: their adjacent contributions are 2·3^j instead of 3^j and their final exponents agree. Therefore b≤2^(h−j)(3^j−2^j), the value with all O first; no assertion that this rearranged word is legal is needed.

For h odd and j even, setting x=s² gives
```
(2^((h+1)/2)d)^2 − (3^(j/2)s)^2 = b.
```
The two integer factors are positive, and the smallest positive difference between the first square and a smaller square is 2·2^((h+1)/2)d−1. Hence
```
2^((h+3)/2)d − 1 ≤ 2^(h−j)(3^j−2^j) ≤ 2·3^(h−1) − 2^h.
```
The last bound uses j≤h−1 and monotonicity in j. This is a condition on a split square source at the actual landing, not just on formal integral affine coefficients. It also excludes all shorter split words when the displayed bound fails for each eligible h.

On the [two square-first-drop Pell rays](https://github.com/eliottcassidy2000/math/blob/e027ed462771fd44874fd7852e693527fffa7f92/research/collatz-earliest-square-chord-square-drop-two-pell-orbits.md), the least d is 79,901. At h=15 the bound permits at most d=18,619; at h=17 it permits d≤83,947. Thus the entire pair of rays requires at least 17 steps in this parity bank, and for any fixed cap only finitely many ray points can even pass the bound. It gives no existence at 17 and does not constrain the other nonsplit parity banks.

```js
function cap(h){return (2n*3n**(h-1n)-2n**h+1n)/(1n<<((h+3n)/2n));}
if(cap(15n)!==18619n||cap(17n)!==83947n)throw Error("height cap");
for(let h=3n;h<=15n;h+=2n)if(cap(h)>=79901n)throw Error("short split word");
```
