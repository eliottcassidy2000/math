# Twelve moving fronts attain period 512 at minimum height 185

In the same [synthetic moving-front model](https://github.com/eliottcassidy2000/math/blob/cf23e977a5f01ca175af31fb0fd5caa40d5548c4/research/gilbreath-eleven-moving-fronts-period256-minimum108.md), width twelve attains the upper bound of 512. A periodic witness of least period 512 is
```
185,32,84,6,65,0,30,0,34,0,0,2
```
The exact minimum height is **185**. The cap-192 ordered search in the linked standalone C++ replay first succeeds with this witness. Its outer loop exhausts every smaller first coordinate, starting at zero, before that success. Any orbit of cap at most 184 would have been examined. The witness period is independently verified by applying 512 simultaneous updates and checking that no earlier update returns to the same row.

## Why the first nonzero front is exactly the periodic height

This property applies at every width. Let a>0 be the first nonzero coordinate of a periodic row. It is fixed because the two coordinates to its left are identically zero. Induct through coordinates to its right. When the predecessor pair takes values in [0,a], write one update as F(x)=||x−b|−c| with b,c≤a. The interval [0,a] is invariant. If x>a, then |x−b|=x−b, and |x−(b+c)|≤x, with strict inequality whenever b+c>0 (since b+c≤2a<2x).

There cannot be two consecutive identically zero predecessor traces to the right of a. Any such pair would force the next predecessor to be identically zero by the update at the right zero, and recursing left would erase a. Therefore at least once per forcing period, b+c>0. A coordinate above a strictly drops during its return period, or else enters [0,a]. Neither is compatible with periodicity above a. Induction proves that the maximum of the periodic row, in every phase, is exactly its first nonzero coordinate.

For a maximal period 2^(K−3) at K≥5 there are no leading zeros at all: deleting a leading zero leaves the same evolution at width K−1, whose proved upper bound is smaller. An ascending search can consequently use its outer first coordinate as the cap of every remaining read, and drop the a=0 branch. This is a structural reduction, not an observed correlation between heights.

## Minimal replay

Compile the code in the [width-eleven note](https://github.com/eliottcassidy2000/math/blob/cf23e977a5f01ca175af31fb0fd5caa40d5548c4/research/gilbreath-eleven-moving-fronts-period256-minimum108.md) with `g++ -O3 -std=c++17`. Run `./a.out 192 12`. The first line is `found 192 12 512: 185,32,84,6,65,0,30,0,34,0,0,2,`. No prime row or unrestricted Gilbreath conclusion is claimed. The next unresolved question is whether the bound doubles once more at width thirteen.
