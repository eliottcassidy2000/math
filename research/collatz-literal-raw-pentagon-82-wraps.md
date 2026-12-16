# A literal raw pentagon at 82 wraps on both merger rails

The isolated raw one-cell-per-edge pentagon has a [32,82] wrap bracket on either fixed-gap-12 signed merger rail: [affine lower certificate](https://github.com/eliottcassidy2000/math/blob/b26244553bf5fd93b985f8f6c54365ea2cbc9087/research/collatz-five-cycle-raw-exceptional-veto-at-27.md) and the construction below. The five baseline *orders* are all the smaller orders, not different choices made after the hidden scale is known. Only the known common row bit is removed; no baseline read or physical XOR is needed. This is a five-cycle, not the Petersen full-edge bank or a one-fault pentagon decoder.

## Orders and cells

Let U=1536n+1; use V=1536n+307 on rail 297 and V=1536n+1229 on rail 1227. Write M=UV. The lower orders are a_i M−d_i in index order 0…4, with
```
a = (16,21,26,36,41)
d_297 = (7,6,5,3,2)
d_1227 = 12-d_297.
```
These orders have the claimed residues modulo 1536; upper orders add 12. The pentagon is 0–3–2–1–4–0. Its five cells are (kU,lV), with successive (k,l) equal to
```
(32,36), (26,36), (26,42), (21,41), (32,41).
```
They occupy one common square of radius at most 42 max(U,V)=O(sqrt(M)), far smaller than the least order. The largest product is 1312M, less than 83(16M−d_0) for large n. The wrap count is 82 at the root.

For P=cM, c=kl, endpoints are precisely the indices with a_i dividing c. Since 0<d_i<12, the lower quotient is c/a_i and upper is c/a_i−1 there, for large M. Away from an endpoint, both quotients stabilize at floor(c/a_i). Check these five rows of lower quotient parity, in order: 00000, 00000, 00000, 11111, 00000. Thus removing the known product parity and, for the fourth query, a fixed one, leaves the exact edge-incidence bit. The reflected shift preserves all raw words in this construction, by keeping the order thresholds strictly on either side of cM.

At n=1 all coordinates and raw quotient parities already pass:
```
[["297","2832691",["45323049","59486505","73649961","101976873","116140329"],[[9,0,49184,66348],[12,0,39962,66348],[6,0,39962,77406],[18,1,32277,75563],[17,0,49184,75563]]],["1227","4249805",["67996875","89245899","110494923","152992971","174241995"],[[9,0,49184,99540],[12,0,39962,99540],[6,0,39962,116130],[18,1,32277,113365],[17,0,49184,113365]]]]
```
Each entry is [rail,M,orders,rows], with each row [incidence mask, quotient-parity baseline, first coordinate, second coordinate]. The [consecutive-coefficient Petersen construction](https://github.com/eliottcassidy2000/math/blob/bc7d9954334c481c8c6b32352e86b7bac9bdc353/research/collatz-petersen-three-hundred-wrap-shifted-multiple-bank.md) suggests designing the affine coefficients before factoring; the [literal triangle](https://github.com/eliottcassidy2000/math/blob/764d7f21f1f09a764c366660fbb81601e966686f/research/collatz-fixed-gap-triangle-exact-eighteen-and-twenty-six-wraps.md) and [30-wrap calibration gap](https://github.com/eliottcassidy2000/math/blob/9544811bb9439706a318a8e4f99478322c616055/research/collatz-30-wrap-named-support-raw-eight-fixed.md) explain why checking exact flip supports alone is not enough. The upper bound here comes from enforcing both conditions together on the finite quotient rows.
