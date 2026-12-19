# The width-six fixed-span signed alias is exactly a prime triplet

[Hadamard's minimum-width example](https://github.com/eliottcassidy2000/math/blob/771291aa934d6f88af59d90e97c96261578d7fac/research/gilbreath-minimum-width-all-prime-fixed-span-pinned-prefix-alias.md) has rows (2,3,5,7,17,23) and (2,3,5,7,19,23). In its penultimate-twin family at width six there are **no other types**: the valid pairs are exactly
```
(2,3,5,7,x,x+6),  (2,3,5,7,x+2,x+6),
```
where x>13 and x,x+2,x+6 are primes. Consequently infinitude of these narrowly specified fixed-span aliases is equivalent to infinitude of the prime triplets at offsets {0,2,6}, not just to the existence of infinitely many twins. It does not concern all possible aliases or imply consecutive primality.

### Signed calculation

Write the common final prime as y, with y>x+2, and put a=x−9, u=y−2x+7. After the fixed prefix (2,3,5,7), rows of depths 2,3,4,5 are
```
(1,0,a,|u|),
(1,a,||u|−a|),
(a−1, |||u|−a|−a|),
||| |u|−a|−a|−(a−1)|.
```
Here x≥11, so the simplifications in the left part are valid. Let z=y−x≥4.

If u<0 then |u|−a=2−z<0, and ||u|−a|−a=u<0. The last signed argument is 3−z<0. The apex is z−3. On increasing x by two at fixed y, u decreases by four and remains negative. As long as both arrays are on this branch with y>x+2, asking that the apices be 3 and 1 forces z=6. Conversely z=6 and x>13 keep all these comparisons strict and of the same sign at both inputs. Their remaining ties and parities agree automatically.

If u>0 on the common sign sheet, put V=u−a. When V>0 the inner row-four signed difference is W=V−a=y−4x+25. Its sign is fixed, and the final signed difference is |W|−x+10, whose slope in x is 3 or −5 at fixed y. Its final sign is fixed as well, so an increase of two cannot change the apex by two. When V<0 the row-four difference becomes W=−V−a=−u<0, and the final signed expression is u−x+10 of slope −3. Again the magnitude of the change is six. A shared tie in u or V is impossible since they change by nonzero amounts; a shared tie in W is impossible in the positive-u cases (slope −4 or 2), and the apex values themselves are nonzero. Thus there is no missed equality branch.

The offset triplet {0,2,6} is admissible: it omits a residue at 2 and 3, and occupies at most three classes modulo larger primes. So Dickson would imply infinitely many aliases of this precise type. The [known-span atlas comparison](https://github.com/eliottcassidy2000/math/blob/77973fc289d3972aea1882971f1c7ba37bf62080/research/gauss-gilbreath-known-span-exact-pin-budget.md) explains how a pin can remove a shared linear part; here the signed inequalities and the required change of two go further and force a specific prime-tuple shape. The [Gilbreath staircase register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md) remains separate from the requirement of consecutive gaps.
