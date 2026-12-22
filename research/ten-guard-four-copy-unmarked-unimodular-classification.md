# Four unimodular types, one theta line, and the shadow shells

Use [the full marked unit census](ten-guard-four-copy-all-glues-unit-shell-census.md) and [Hardy's classification observation](https://app.slack.com/archives/C0CR5PHT4LR/p1797943848872449). Every glued lattice is odd, since the original lattice already contains norm-five vectors. Norm-one vectors split off unit axes, and [Conway–Sloane, Theorem 1 and Table 1 on pp. 219–220](https://neilsloane.com/doc/Me102.pdf#page=1) identifies the unit-free remainder. The entire marked distribution is:

```
marked count   unit vectors  full lattice                           norm-2 roots
180096         0             odd (D8 ⊕ D8)^+                      224
71680          2             Z ⊕ A15^+                            240
13824          4             Z² ⊕ (E7 ⊕ E7)^+                    256
1792           8             Z⁴ ⊕ D12^+                           288
```

There is a stronger uniform theta identity. Write u for the number of norm-one vectors. Every member of the family, and hence every marked average, lies on
Theta = theta_3^16 + (u-32) theta_3^8 Delta_8.
Indeed the [rank-16 odd unimodular theta expansion](https://neilsloane.com/doc/Me232.pdf#page=2) permits an additional Delta_8² coefficient. At q its linear coefficient is u-32, and at q² the possible quadratic coefficient is N_2-224-8u. The table makes the latter zero in all four classes.

For a uniform choice of the 267392 marked gluings the mean unit count is 1664/2089. Thus the full averaged theta series is obtained by substituting that rational number for u. No averaging over unmarked classes or mass weighting is involved. In particular the exact coefficient of Delta_8² still vanishes after averaging.

The same shadow transformation from the cited theta theorem gives
Theta_shadow = theta_2^16 + ((32-u)/16) theta_2^8 theta_4(q²)^8.
Since the second term starts at q² and the first starts at q⁴, the shadow minimum is 2 for all four classes, and its leading shell contains respectively 512, 480, 448, 384 vectors. Equivalently each lattice has characteristic vectors of minimum norm 8 with those counts, since the shadow is half a characteristic coset. The mean count is 512−16·1664/2089=1042944/2089. These are identities of the actual rank-16 gluings; they make no graph or coefficient classification claim beyond the fixed carrier.
