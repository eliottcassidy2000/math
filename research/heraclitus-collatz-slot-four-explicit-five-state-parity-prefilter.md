# Modulo five labels half of the emitted slot-four candidates

This is the raw-square test for the third-join slot-four scan in the [length-82 certificate](https://github.com/eliottcassidy2000/math/blob/b87b6d3064b51c6da32fc72f9993c0b5709adc6e/research/heraclitus_collatz_third_square_join_exclusion_82_whole_initial_ascent.md), not [the named twenty-odd square-source register](https://github.com/eliottcassidy2000/math/blob/eec9604865fe2dbc6a7a5b0d2c8350de973fe0ac/research/hardy-collatz-twenty-odd-mod-five-reverse-register.md). That register motivated moving the cheap residue read ahead of the shared phase bank. Here the tested square is the chord of the original seed with the third source.

The Pell point has initial coordinates (1,1) and evolve by (u,v)→(5u+12v,2u+5v). Modulo 5 this swaps the coordinates and multiplies both by 2. Thus v²=(-1)^e modulo 5, with e the **same exponent** indexing the linked prime bank. In slot 4, write A for the emitted integer `ca`, C for `co`, and h for the odd-inverse count. In the original gate the payload is F(U v²+V), with
`F=16·3^h·14755320499`,
`U=8·3^20·A`,
`V=92064214136·A+16·14755320499·C`.
Reducing its coefficients exactly gives the following two predicates:

    even exponent: 3^h (A+C) is 0,1,4 mod 5;
    odd exponent:  3^h (2A+C) is 0,1,4 mod 5.

This is equivalent to the existing p=5 mask, not another independent test to multiply into the bound. An earlier implementation can initialize the shared mask with just the surviving parity, or reject immediately if neither works. In particular the p=5 step never chooses among different exponents of the same parity. For length 82 the parity distinction disappears identically at h=0 mod 4 because A=27(2^82+3^h) then vanishes mod 5.

Among the **251,535 exact emitted tapes**, 65,462 require even exponent, 64,921 require odd, and 121,152 allow both at this prime. Thus 130,383 of them already carry a forced exponent parity from the single prime. None allows neither, as expected after the original mask filter. This census is conditional on the existing width-82 enumeration; it is not a density of genuine joins or of raw starting seeds.

```python
from collections import Counter
from pathlib import Path
from hashlib import sha256
p=Path("sharded-82.tsv")
assert sha256(p.read_bytes()).hexdigest()=="532c4e09e2ab0650466e9b90d5b4baee675ec96902d417d09affff42bd054039"
counts=Counter()
for line in p.open():
 j,L,h,c,A,C,w=map(int,line.split())
 assert (j,L)==(4,82)
 g=pow(3,h,5)
 even=(g*(A+C))%5 in (0,1,4)
 odd=(g*(2*A+C))%5 in (0,1,4)
 if h%4==0: assert even==odd
 counts[even,odd]+=1
assert counts=={(True,False):65462,(False,True):64921,(True,True):121152}
```

An allowed parity still only preserves one coordinate of the exponent register. In particular it does not replace the linked ternary/primes test, nor re-open the proved width-82 exclusion.
