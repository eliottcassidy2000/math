# Four named mod-three exclusions are necessary and sufficient at modulus 43

Keep the four [248-gap anchors and ordered mod-43 word](https://github.com/eliottcassidy2000/math/blob/64a67787f055086ea2e5b8337dba0056a009e854/research/fermat-gilbreath-248-least-residue-modulus-with-odd-labels.md) and retain odd candidate labels and strict increase. Instead of excluding multiples of three at every slot, check only **−139, −138, −48, −47**. Those four checks recover the full source, and each is necessary even to recover the seven marked depth-172 heights. This is a different residue/check tradeoff from [Littlewood's twelve slots at mod 56](https://github.com/eliottcassidy2000/math/blob/88c026fb3ba30a27dee2de69a4a5db5b315ff7f4/research/gilbreath_248_twelve_wheel_checks_moving_support_gluing.md).

With parity supplied, mod 43 is mod 86. On the right segment the slack quotient is zero and there are no choices. On the left, it is a nondecreasing tape k_i in {0,1,2}, and the four checks exclude exactly the listed value:
```
slot   actual k_i   excluded k_i
−139       0              1
−138       1              0
 −48       1              2
 −47       2              1
```
The checks at −138 and −48 force the entire interval between them to equal 1. The two adjoining checks then force −139 to be 0 and −47 to be 2, so monotonicity determines everything. This also gives a direct upper proof without a path count. With no mod-three checks there are binom(182,2)=16,471 left lifts (two ordered-with-repetition increments in 181 transition slots).

For necessity, when one of the four slots is unchecked, move just that source to the following composite label. The other 302 labels remain actual, so *every other possible mod-three check* passes; strict ordering and all anchors survive. The replayed marked output differs as follows:
```
unchecked   signed shift   moved source   output offset   old → new
 −139           +86          191910219         +16         6 → 2
 −138           −86          191910153         +16         6 → 2
  −48           +86          191911983         +16         6 → 10
  −47           −86          191911905         +40        24 → 44
```
Insert these four singleton shifts into the [standalone ordinary-difference replay](https://github.com/eliottcassidy2000/math/blob/007b1ddbd425230cdaf904e63aedc06374405659/research/fermat-gilbreath-248-least-even-residue-modulus.md), omitting its blanket mod-three exclusion only at the changed site. This is conditional on the observed raw word and anchors of one real prime fixture, not a generic bound for all prime windows.
