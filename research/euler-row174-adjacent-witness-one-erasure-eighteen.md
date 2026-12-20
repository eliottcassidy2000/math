# Whole-test erasure at eight million: the adjacent witnesses alone cost eighteen tests

Use the [twelve exact adjacent-edit clauses at row 174](https://github.com/eliottcassidy2000/math/blob/d1658baa57e2caf4e1f15d1dc139361e244b0c45/research/shannon-gilbreath-eight-million-adjacent-balanced-witness-census-eight-lower.md) for the 8,388,608-gap coarse tape. If **any** selected prime test may be lost, a surviving bank must double-hit every rejection clause. These twelve witnesses force at least **18** prime tests, with largest test at least **6,943,751**. Both bounds are attained on the twelve-witness subproblem. This is a lower bound for robust certification of the full prefix: the ordinary [eight-prime optimum](https://github.com/eliottcassidy2000/math/blob/a497ce0ffc2f8ec2e7e4c7e1ab45923a3a6978fb/research/shannon-gilbreath-eight-million-globally-optimal-eight-prime-panel.md) does not price loss of a whole baseline test, and arbitrary larger linked changes have not been replayed for the new banks.

The five two-element clauses force all ten primes in their union:
```
{3,6943751}, {11,1893757}, {61,341501}, {5897,15887}, {809,151007}.
```
The seven other clauses split. Those containing an already forced 3 or 11 are handled by adding one of {71,48871}; choosing 71 also pays the clause {3,13,71,7523}. The three disjoint groups {5,23,181141}, {13,17,35381}, {7,2003,8713} need two each. The extra clause {5,19,197233} intersects those groups only in 5, so even if 5 is bought it requires another prime. These account for ten plus one plus six plus one. At equality, 5 is forced, take one of {23,181141}, one of {19,197233}, two of {13,17,35381}, and two of {7,2003,8713}. The additional 71/48871 choice is free unless neither 71 nor 13 is taken, in which case the clause {3,13,71,7523} fails. Thus the number of optimal banks for these witnesses is 2·2·3·(3+2)=**60**. All sixty have ceiling exactly 6943751.

For example:
```
{3,5,7,11,13,19,23,61,71,809,2003,5897,15887,35381,151007,341501,1893757,6943751}
```
double-hits every named clause. They are prime divisibility tests, not physical gap observations or repeated copies of a test. The five two-element clauses also show that if any **two** whole tests may disappear, this certificate model is impossible at row 174 even with all primes: erase both possible rejectors of one actual legal bad tape.
