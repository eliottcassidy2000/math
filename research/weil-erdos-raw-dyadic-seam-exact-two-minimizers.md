# Exactly two eventual minimizers of the raw dyadic seam defect

The [raw-defect localization theorem](https://github.com/eliottcassidy2000/math/blob/35cdaf172e4beaf375d71b848b1a1fb0df8ae308/research/heraclitus-erdos-omission-sharp-nonzero-dyadic-seam-gap.md) puts every minimizing word into a finite bank of templates with a bounded prefix and suffix around one long switch run. The [Perron-constant theorem](https://github.com/eliottcassidy2000/math/blob/453dac85276f3e199bfd4109b02f9dafe6df3c31/research/cauchy-erdos-dyadic-raw-gap-exact-perron-constant.md) gives the minimum leading coefficient. Tracking the three equality flags in its suffix inequalities shows that, for every sufficiently large repeat/switch length L, **exactly two** words minimize the positive absolute read:
```
start 10 (integer part 1, first bit 0):
B^(L−2) AB
B^(L−5) ABBAB.
```
They tie identically, not only to leading order. Their physical signed defects are opposite, and their seam coordinates differ by precisely 26·2^(−m), where m=L+2.

## Equality flags

In the normalized suffix calculus put λ³−4λ−16=0, λ>0. The initial Perron row is (1/λ,1,4/λ²), so all three lower bounds u≥1/λ, v≥1, u+w≥λ/4 are initially tight. Write U,V,S for these equality flags. Under A/λ, the first two new bounds are strictly exceeded, and the last is tight exactly when old U and V are both true. Under B/λ, the new flags are (V,S,U∧V), because λ/4=4/λ²+1/λ. Thus all-B words preserve (1,1,1). After the first A the flags are (0,0,1), successive switches give (0,1,0), then (1,0,0), then (0,0,0). An A during those transient states also gives (0,0,0), which is absorbing.

The strict terminal-type comparisons in the Perron theorem require a cheapest suffix to end in AB. Its magnitude is 16u/λ² just before those last two letters, so equality requires flag U. The only ways to retain U there are a pure switch string or a pure switch string followed by ABB. In the finite localized bank, every other template has strictly larger leading constant, including all other starts and any prefix with a repeat. Taking L sufficiently large excludes that finite collection. This argument gives eventual exactness, not a claim about the first depth at which the pair wins.

## Equality at finite depth and the two addresses

In original integer matrices, the first coordinate after BBB and after ABB is the same linear form 16u+4v. The final AB then has signed compressed read −16 times that first coordinate. Split off the common initial B^(L−5), and apply this identity to get exactly equal absolute values for the two templates at every L≥5. Thus the exact eventual minimum is 16 times the first coordinate of (0,4,0) B^(L−2). That coordinate sequence satisfies x_(n+3)=4x_(n+1)+16x_n with x_0=0, x_1=4, x_2=0, by the switch characteristic polynomial.

For the bit b reached after B^(L−5), the tails BBBAB and ABBAB give complementary five-bit strings. At b=0 they are 10110 and 01001, whose values differ by 13. Appending the common terminal 1 doubles that difference to 26. At b=1 the two roles reverse. Their last prefix bits are opposite, and the [physical signed read](https://github.com/eliottcassidy2000/math/blob/4bbe3906b09f7511f07e28174efdf2e826644691/research/euler-omission-all-dyadic-seams-universal-leading-balance.md) on the corresponding compressed rows is respectively +2g or −2g, where g=(2,−3,2). Hence the two equal absolute raw minima have opposite physical signs.

Direct enumeration through L=17 verified the various small-depth exceptions; the proposed pair wins at L=12,14,15,17 and does not win at L=13 or 16. The eventual argument is essential. This is the reference host only. The [relative-defect address dictionary](https://github.com/eliottcassidy2000/math/blob/19473fc1866d4464aa425c9a1c7a4c46b085c337/research/weil-erdos-balanced-seam-marked-microscopic-defect-spectrum.md) tracks a different observable.
