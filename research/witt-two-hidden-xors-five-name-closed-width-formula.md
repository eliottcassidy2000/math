# A closed width formula for two hidden XORs on five names

Specialize [Riemann's conditional parity-bank theorem](https://github.com/eliottcassidy2000/math/blob/d19e4a3c6c895cbfa03cb8294253810ad4ad5404/research/riemann-witt-several-hidden-xors-parity-slice-budget.md) to three core names and one free name, in addition to the anchor. For slice coefficients t₀,t₁ let T=|t₀|+|t₁|. The hidden pair is −4(t₀+t₁,t₀−t₁). For minimum even pair separation 2s, set u=max(s−T,0), v=max(s−2|t₁|,0). The **exact minimum width** is
```
4T + max(2v, 2u+v, 3u+ceil(v/3)).
```
Thus no residual integer program is needed in this first genuinely joint case. For minimum odd separation 2s−1 without a same-parity restriction, subtract one from the displayed width if u or v is positive, and subtract nothing otherwise. The joint signed report, not its magnitudes, determines v.

## A five-word unequal-separation code

Call the free word and the anchor the special pair. The common residual array must separate the special pair by at least b=2v and every other pair by at least a=2u. We prove that its minimum length is
```
f(u,v) = max(2v, 2u+v, 3u+ceil(v/3)).
```
Let w be the actual number of columns separating the special pair, so w≥b. Three lower bounds on length n follow.
1. The special pair itself gives n≥b.
2. Across the six special-to-core pairs, a special-splitting column contributes exactly three separations, and other columns contribute at most six. Thus 6a≤6n−3w and n≥a+b/2.
3. Each of the five-name columns is a cut with at most six separated pairs. The total pair demand is 9a+b, so n≥ceil((9a+b)/6).

These are three different obstructions; none should be replaced by an average over the two hidden reads.

## Five small blocks attain all three regions

In the following list, concatenation adds both demands and lengths. A core word may coincide with a special word only when its specified distance is zero. For each block the first two words are special.

| Demands (u,v) | Length | Construction |
|--:|--:|--|
|(1,0)|3|Repeat 000 as both specials and use 011, 101, 110 as core words.|
|(1,1)|4|Take any five distinct four-bit even words.|
|(2,2)|7|Take five rows of the seven-coordinate binary simplex.|
|(2,3)|7|Take specials 0000000 and 1111110. The core rows have supports {1,2,3,7}, {1,4,5,7}, {2,4,6,7}.|
|(1,2)|4|Take specials 0000 and 1111 with three distinct weight-two words.|
|(0,1)|2|Take specials 00 and 11 with zero core words.|

For v≤3u/2, write v=3h+r with 0≤r<3. Use h copies of (2,3), then, when r=1 or 2, one copy of (1,1) or (2,2) respectively. Fill remaining u with (1,0). The width is 3u+ceil(v/3). If 3u/2≤v≤2u, take 2u−v copies of (2,3) and 2v−3u copies of (1,2), for width 2u+v. For v≥2u use u copies of (1,2) and then v−2u copies of (0,1), for width 2v. These regions also describe which lower bound controls the exact maximum, with possible ties at their endpoints.

For an odd target, after the even bank distances have been subtracted, each positive residual requirement is odd. Appending a parity bit rounds them up to the even problem, proving a lower bound one below it. Puncturing one column of the even construction attains that lower bound. Do not puncture when all residual requirements are zero.

The six small blocks suffice at every scale. The result does not determine the residual cut-cover problem for more free names, and does not assert equivalence under tournament vertex relabelling or arithmetic descent.

## Archive transfers

- [March tournament score/cycle split](https://github.com/eliottcassidy2000/math/commit/484e61c81f70e3a2a9fbfed08d68f6807c394ff5): separate cuts that touch the marked pair from those whose statistic survives only in the common quotient.
- [July simultaneous balanced cuts](https://github.com/eliottcassidy2000/math/commit/59b85d27153660d7a0873f7a2997ee79adf910d7): a total cut budget is useful only when a compatible set of cuts meets every named demand.
- [November exact completion gap](https://github.com/eliottcassidy2000/math/commit/fa2b75970b49c6d8d8a14498de006e6121cf2810): split the residual inverse problem into obstructions and exact completion blocks.
