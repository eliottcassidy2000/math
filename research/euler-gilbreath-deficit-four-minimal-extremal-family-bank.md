# Three of four affine families are necessary and sufficient

The [exhaustive deficit-four depth-nine census](https://github.com/eliottcassidy2000/math/blob/e8fe2d1a84910f7fe74623c1598dbed36db1f1b3/research/gilbreath-depth-nine-extremal-cap-class-census-deficits-two-three-four.md) has four extremal templates in listed order A,B,C,D. The unique minimum bank covering all 231 large-cap classes is A,C,D. B adds witness multiplicity but no new cap class.

All require cap M≡1 mod 3 and pass every cap class mod 11. The exact remaining tests are:
```
family  M mod 5    M mod 7
A       0,1        3,4,5,6
B       0          1,2,3,4,5,6
C       4          any
D       0,1        0,1,2,3,4,5
```
To verify independently, replace each slot above half of the representative cap 565 with M plus its signed deviation. At each prime scan its cap residues and check whether the eleven cumulative offsets (twice slot+1 per interval, meaning twice the positive half-gap) cover the field. If the offsets do not cover it the template passes. The source proof certifies exhaustion of extremal families.

The cap cells (M mod 5,M mod 7)=(1,6),(4,0),(1,0) require A,C,D respectively, by CRT. Every cap allowed by B belongs to A when its mod-7 coordinate is 6, or D when its mod-7 coordinate is 1 through 5. Thus B is redundant for existence. There are 21 occupied mod-35 cells, and CRT frees all eleven mod-11 coordinates, producing 231 classes. The observation-versus-lift distinction in the [rooted atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) is exact here: B survives as a real named affine template, but forgetting which template produced the cap class erases all evidence that it was needed. This is a wheel result, not prime adjacency.