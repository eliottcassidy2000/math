# A sharp translating bank of persistent modular defects under a constant feed

The [one-site lifetime theorem](https://github.com/eliottcassidy2000/math/blob/c1a5357f0126c629b157c46e8066a2c9add2905f/research/gauss-gilbreath-sharp-one-site-hot-alias-lifetime.md) assumes that the hot masks stay equal. Dropping that condition creates a sharp, different regime: the synthetic integer sweep admits r independent named discrepancies that translate forever under **one constant positive half-gap**, with equal full residues modulo m, equal parity, equal maximum, and equal apex.

Put g=lcm(2,m). The least height cap for such a *rigid separated bank* of r≥1 binary pivots is exactly
```
H = g·2^(r−1).
```
Here rigid means the bank moves one index right per append, every common site inside the bank retains its height under this transport, and each pivot always has the same two unordered possible heights and may permute its bit. Consecutive pivots have at least one common site between them and the final pivot has a common successor. The minimum is for this explicitly marked model, not arbitrary dispersing or periodically varying differences.

## Construction

For D_i=g·2^(r−i), concatenate the r two-site blocks
```
(ε_i D_i, D_i/2),      ε_i∈{0,1},
```
after a single leading site H. The rule for a given appended h is y_0=h, y_(j+1)=|y_j−x_j|. Always append h=H. After scanning the old leading site and any zeros already there, the common incoming value at the first pivot is 0. Thus the first pivot preserves its bit. The next comparison against D_1/2 equalizes the two possible scalar walks at D_1/2=D_2. This is the incoming value at pivot 2, so its bit swaps: 0 goes to D_2 and D_2 goes to 0. The same fold equalizes at D_2/2=D_3. Continue through the final common site. Each append has inserted one more zero just after the leading H and shifted the rigid bank one step to the right; the initial bit never changes and all later bits alternate. In all 2^r states full residues mod m and parity agree at every time; maximum H and final apex g/2 agree. Hot masks distinguish the bits as intended.

The starting rows are realizable by strictly positive integer half-gap tapes although some internal cells can be zero. Inverting a front x with first entry >0, take the last half-gap x_0 and the earlier row whose entries are x_j+x_(j+1). Its own first entry is still >0. Iterate backwards.

## Why this cap is sharp

At any two-valued pivot write its marked unordered values a<b. The first common successor has to equal their midpoint (a+b)/2 to make scalar walks rejoin, because that successor's two outgoing values must agree. The single common transmitted value there is (b−a)/2. Rigidity requires it to equal that common site's own height, so a=0. Consequently every nonconstant pivot is {0,D} with D a positive multiple of g (evenness comes from the integral midpoint).

Through intervening common sites, each incoming common positive value u is transformed to that site's own unchanged output height x. The equation |u−x|=x forces x=u/2. In particular the common incoming value remains positive up to the next pivot and is at most half the previous pivot's D. With a positive incoming value, preserving the unordered pair {0,D'} forces that input to be D', since some output must be zero. Thus successive pivot heights decrease at least by a factor of two, and the last one is at least g. The first is at least g·2^(r−1), proving optimality under the stated rigid marking.

I independently replayed all bit assignments at m=2,…,14 and r=1,…,7 for three appends each (9,906 state-step checks). The [period-vs-cokernel archive](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/archive-notes.md) separates a modularly invisible phase from an integer merger; the [same-address archive](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/archive-notes.md) keeps the moving pivot label; and the [local/global read archive](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) keeps the common successor rather than just the discrepancy magnitude. Infinite constant half-gaps are a synthetic control, not a claim about consecutive primes.
