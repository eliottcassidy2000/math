# Two blind sixth steps: Zsigmondy and the unpaid Gilbreath wheel

The [older 63-path clock atlas](https://github.com/eliottcassidy2000/math/blob/f269760db473b7b86fad1edb769ba7021eb509a5/05-knowledge/results/zsigmondy_two_way_clock_marked_63_paths_20261208.md) distinguishes fresh prime channels from new joint periods. The [marked six-hole wheel](https://github.com/eliottcassidy2000/math/blob/5f9ce8fecacfcaf37343ea1e5452f6a36500d9be/research/gilbreath-six-wheel-holes-marked-s6-outer-automorphism.md) asks which marks survive a different projection. Here the two projections have directly comparable support and valuation tables.

## Zsigmondy: new valuation, no new prime

The sixth cyclotomic factor is Φ₆(2)=3. Thus 2⁶−1=63=3²·7; 3 already occurred at exponent 2, and 7 at exponent 3. Radical 21 is precisely the lcm of the two earlier values 3 and 7. It already sees exact joint period 6 as lcm(2,3), although neither component sees period 6 alone. For a **single** prime-power channel, the new depth at 3 does it: 2³≡−1 mod 9 and ord₉(2)=6. By [Zsigmondy's theorem](https://zenodo.org/records/2131326), every n≥2 has a single prime-power witness, and six is the only n that requires a higher prime power on such a single channel. A composite squarefree modulus can of course give a joint witness, as 21 does at six.

## Wheel: support unchanged up to seven, valuation increased

The old pair and the four added holes, written as offsets from 18,540,463, have the following prime marks. The full support column can be checked by trial division. The limited ledger retains only p≤7.

| Mark | Offset | Factorization | Limited ledger |
| --- | ---: | --- | --- |
| Old | 22 | 5·19·195163 | 5 |
| Old | 24 | 7·41·64601 | 7 |
| Added | 4 | 11²·73·2099 | none |
| Added | 6 | 101·183569 | none |
| Added | 10 | 7²·367·1031 | 7² |
| Added | 12 | 5²·113·6563 | 5² |

On the old pair, the maximum valuations at 5 and 7 are (1,1); on all six holes they are (2,2). Thus the support ledger for p≤7 stays exactly {5,7}, but either mod-25 or mod-49 divisibility detects a newly acquired depth that the corresponding mod-p test misses. This is the wheel analogue of the jump at 3 from modulus 3 to modulus 9. The least cutoff that detects *new support* on the wheel is 11. In particular this is **not** a literal Zsigmondy exception: the full wheel support actually grows. The iterated-difference sibling gives zero independently of both ledgers. Neither ledger proves that unpaid extensions cannot recur.

The readout to carry to a next test is the named maximum valuation vector with separate entries for old support, new support, and fold payment. The concurrence at six motivates that choice, not an identification of the two dynamics.
