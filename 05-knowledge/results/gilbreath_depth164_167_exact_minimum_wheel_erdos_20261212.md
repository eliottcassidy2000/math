# Exact minimum complete gap-wheel cutoffs: 269 and 277

**Finite exact result, December 12, 2026.** For the two new shifted-row-85 height-six words in [split-wing session 227](https://github.com/eliottcassidy2000/math/commit/4c16a56d7face2f1bc3147752e723b7474cc3630), the least prime cutoffs of complete gap wheels are **269 at depth 164** and **277 at depth 167**. The same holds for the reversals. The upper wheels are from [Fermat's joint replay](https://github.com/eliottcassidy2000/math/commit/9141f788cc9da89cb30b0613094a4a827d49ee32); Parmenides independently gave the same cutoffs. The new lower bounds rule out **every** wheel through 263 and 271, respectively, not just local repairs of the reference wheels. This does not give prime occurrences or a proof of Gilbreath.

| Depth | Last excluded cutoff | First feasible cutoff | Branches | Integer leaves | Smallest verified leaf margin |
|---|---:|---:|---:|---:|---:|
| 164 | 263 | 269 | 2 | 5 | 17 |
| 167 | 271 | 277 | 15 | 111 | 1 |

**Independent concurrent proof.** [Shannon's proof and verifier](https://github.com/eliottcassidy2000/math/blob/f9eea3fc98be2d697fe17e7077e5a93970e12c90/05-knowledge/results/shannon_gilbreath_depth164_167_exact_minimum_wheels_20261212.md) reached the same minima with 67 and 281 integer certificates at the two lower cutoffs. This independently generated tree uses 5 and 111 leaves by branching on the current fractional phase menus instead of always starting with the added cutoff prime.

## Why the certificate is exact

Let the marked half-offsets be the prefix sums of the half-gaps, including both endpoints. At an odd prime p the legal phases are residues not containing any mark. A legal phase covers the intervening unmarked half-offsets in that residue. Prime 2 handles the other parity. There is exactly one chosen phase per prime. Cover feasibility is monotone in the cutoff here because every added prime has a legal phase. The replay checks this through the exhibited upper cutoffs; above them the mark count is smaller than the prime. Reflecting h to W−h conjugates both the legal phases and their cover relations.

Remove gaps covered by uniquely legal phases. For what remains, a proof node either:
* **Branches on one prime p:** for every distinct nonempty intersection of a legal p-phase with the remaining gap set, remove that intersection and p and verify the corresponding child. An empty intersection needs no extra child: replacing a covering choice that covers nothing in the current state by any nonempty legal choice cannot erase coverage of a remaining gap. The branch has at least one nonempty choice.
* **Closes by weights:** for nonnegative integer weights on the remaining gaps, the total required weight exceeds the sum over remaining primes of the greatest weight of any one legal phase. Every cover would have to supply at least the required weight, even if some gaps were covered more than once.

The unreduced weighted relaxation at 263/271 did not by itself give a separating inequality in the exploratory LP. The useful change is to condition on a few exact phase choices, then apply the same weight argument in each child. A numerical solver suggested the branches and candidate weights; it is not part of the proof. The verifier recomputes every phase mask and strict inequality using integers, rejects an omitted root child and an all-zero weight certificate, and independently checks both upper phase lists. The base64/gzip blocks are literal trees, not checksums or solver logs. Decompressed nodes are JSON pairs `[prime, children]` or `[0, integer_weights]`, in the explicit orders used below.

## Three archive transfers

- [September Collatz/Tait and excluded minors](https://github.com/eliottcassidy2000/math/commit/f5f9f8e410bf6a4b8ff7b56c9957c926847d27dc): restricting to odd d dividing r intertwines the two-branch maps by `T(q,r)(dx)=dT(q,r/d)(x)`. It suggested checking the exact restricted state at each branch, not mistaking a census boundary for an exclusion. No Collatz orbit claim transfers.
- [October Parker collision gluing](https://github.com/eliottcassidy2000/math/blob/4f1760fd1eff346767c032524c932d5e317401d2/05-knowledge/results/session55_parker_fields_integer_lifts_20261025/SYNTHESIS.md): actual named collision masks, not local yes/no flags, glue by intersection. Here the dual interface is named covered-gap masks composing by union. Neither a row total nor an overlap count identifies the residual instance.
- [November Zsigmondy wheels](https://github.com/eliottcassidy2000/math/commit/b5e79967755c60fcd7fdd3ed0183a6e5e475a8b8): one phase per prime also governs exponential covering sets, but their ambient cyclic group and orders are different. Import the per-prime capacity bound and exact mask test, not the odd-part cover criterion.

## Standalone replay

```python
# Python 3.10+. Standard-library verifier: no optimization solver needed.
import base64, gzip, json
from math import isqrt

WORDS = ["169518795633343932975435127578157275337896757992121578159433923396739356723739923613965136573695169596375457543576959615769576953615361596973653769956979657327998999198","199989972375679965996735637369516951635967594951695961536975457365996159637563156931632993732765315367398933495187512129975949873357275187572153457923934333659781594"]
UPPER = [[277,[[61,23],[73,38],[79,34],[89,40],[97,34],[101,8],[103,52],[107,99],[109,55],[113,31],[127,81],[131,45],[137,93],[139,18],[149,126],[151,89],[157,139],[163,12],[167,67],[173,33],[179,137],[181,178],[191,116],[193,153],[197,132],[199,196],[211,154],[223,181],[227,79],[229,43],[233,162],[239,168],[241,106],[251,201],[257,9],[263,88],[269,211],[271,13],[277,217]]],[269,[[59,48],[67,39],[71,62],[73,23],[79,31],[83,62],[89,75],[97,93],[101,7],[103,25],[107,33],[109,83],[113,22],[127,58],[131,70],[137,37],[139,49],[149,123],[151,79],[157,128],[163,9],[167,2],[173,13],[179,97],[181,110],[191,21],[193,3],[197,82],[199,163],[211,164],[223,15],[227,141],[229,208],[233,40],[239,16],[241,72],[251,121],[257,74],[263,130],[269,51]]]]
LOWER = [271, 263]
CERT = [
'H4sIAAAAAAACA4VdadLjtg68kH+Q4H6Wqdz/Go+9QNKkUvUq+ca2LFEUFyyNBvxn1t+fP+vcfzb+qWXhc7v/HLwrvz91zV+N9iu/'
'2vuvr19E+d0vcXie32m/fd/hD0cOTtOptZ5fzOB3u/6iDn7kod54MT+Pe1k7PC3KPd4nGr13uPeqo/jgbbNMXdCW7of273f35FrR'
'hdt+rezXPZtHD++SHxc7Ha3xedbtRkUvy+9+wV7NwY7r0n/++fHxZ/uhE4NN3ctH/d1zCsbjtnRHDc/c9v3i3uW21+pvB0/bnV/z'
'6sq/Wvf9vD+f7yP06SGbv3uvWnD4dggjfWcjT+UfR8GvDee1+8i6BZ6uzsU74i54yu7L8Zj3RvfsO931nB++vCPVNV/hDhaNdy33'
'WVfk89/RXv2n/t03GOK5f/fo/Rf/D83mnRxOUL/3rhjae7wEP6+qr+9p/Hp2noL3aA3H2224B8emolv9oG2d5TPz7HOXR+FH9r2q'
'zXs0YmkU0B2sEQ6B5h2NovOxnm5MzXOo1ea+7aJO8PlyCNb+9V8rfKiFe/ffWHdI9m2tHLyvgT5svmJ/4NAdGZx51wQ6c5dbxOSR'
'OoIr/nkfUx0IfD4c6T3YNN7ytLuB6l56jwHC+xKcu8rRuQ+HeUOXtlZBG1rR6JYvLbxI/05uadz6njDdNJv1rU/N57+bDd09eBD2'
'+z76vfSHJXhXPhYwLtiNjzOulMAuxVa/A1V/2jq4KvB0pXCh4ss6hpbcwUIu+ozvt166Tzu5D4627+3HmRoU9AEtYwI2lsjivGJd'
'YLLZ8L36zl4LreHJvk1M2uIarZJhuBOFEVYelm7kHsAGOuPX7nd3YtEZrE+MH8b4bqv7vLgI/RmTkgDiBOeGPjVu7bY4x7iaC/S+'
'4ltKvKq3ocfC2bVRQOEwd/AIXgk5itW0sPK90n1TLFS+3qdBf26HT7A9Hr2DezbHufDSuy8oHblD8zq0ARlzHgFw5x2DVTp3B7fj'
'giCh3OT4F+2lHd5cS9v/vp8aK16MP27XqlOmNnRAdt5JvUoIq4+bsVNmQOa2qofmfMb7d0/BYrhf4cxx736Gl7l2PSaSndBfNoI9'
'flfS9BF84iDcvkMhcPscPtjOAbgtXcl+tKg3rrmjILGF69FLjBmkaIPMqlgrvOf9eJfkxH7rfk7NCrYw5f7VtLNwpfDW2NlQZVcS'
'4ypIRQ7C+ozU9vHFVy6YKiHHz9A92El3C03LCvQOi7ZaV7JLNSVMsMs46fgBr644fKhHBUxOZGF/sdnuw91RKtQjdwtA5fKp8Nya'
'MMw0ZviumCumOUeD1+GvejUGhB8kLjYh2sKmxoK6F9/2D7ZI6Cx0HKu86ypohXWkM4rvij1y+8fTJ7/Gg0EorcEtj0emvg5J8cAS'
'uqNxdAra87Vo5959vyPAPU6BcS+FpXGnftkM0JEawbf4izuqPLR47n3Uzf/53XiO5Ec+e/zVPt7e9vEO63zoZAwWr1f7eRvftY5u'
'BVHyfm4wr8FKP/Nz6ZAWXbYrcJv9PtEqfv4rne7jHy5UCFnsLyjAQWU5tJkrZpkCS4usBqUmPt4zOLKdl3KLQrxDaeNk9JLr0GbM'
'neR74X3uvTlbPGmtZ3/jM1fzojWDF0z+9hrBSOIpccfKbsmACDwuVNHS5XfZ0qBqPOcc3Qdr8LbCW/d//skVcHdrl6i4jwrT7TTO'
'PuwQSASu4bsorJ02Tl1S3lf+Ltk2nJ2Zr+t5z7VbrMqr1A+EwL0M2hsbGIZv7z4bSrvybOqcPm1R284oOF9Ppe+63nP6rdwgwWCR'
'X+W4+fA7L+jPje5QLBoGn2GoMAIKZY71yoQkoLyeNNmLpx+6dstY6BzoIWW4u1XssIUqa2L+bNTC4KwyXaDbgqNOWVCtDCvt1tR4'
'OI6VBGFWtQ8h6akU0nS6p0E4wcBCm9NCIWjDsaHb66CkPjBxYIFDDWE4j5XrVpuUpOUjGLDkG9XbUluNGgLK/GDN1GaHBwsgcuEu'
'6f2wb7HkZRQ9oq6N7JoUqK2LensJg2xTS8XxmEyZl7gGveEAWwzjO0ivum1fNP7BNOA4bQnjAuNq0hKCK3N7So1I45wndnl8cJ50'
'z+DY87vXWERzdwEuyFMoqqsfBgQlGitUModGGNQwHgvdxcFQL+7pkM9phjX3a1Ch3+upZoeMuyqDiQsCM4+Js2mHDcQZHs/pWOp3'
'S0MYRbPvFZaes3oHNS5PND4kevEHVQKxGGrrXnzSAtAqbvxConPZhm+PAxk/elfc0dgzrUpyHN6oy6463rOQAlhlnTYgrEU5lBit'
'bt9u6GiTqCyacSwP6DubcXSAsNS5bth1K2GYVCF3EH2joaGvuD/2sD6WgYp2KTPUTWqg4kvuqNGQ5/xzzpbvijN79b3k/kd/BoTi'
'oGBHQkDccxaeAk8Y9hY9sPfrqZ5vuVkQ7/oES8puL+8yeHF2rFMjYATRkzm5UahldR4vwZn76BXLDxurSv7iNKy98F24zStbg1ih'
'ypgyLrd2wlKD0EzYI1d3dznyvO4+iGcelhibxC0eG5MWKx2yu8TRRqNL0igV0MLdhjYyq5wJmJSYb+r9Kreo0rCtRCFymhrNwF5p'
'80M/yCxaXuFTIw2HQdY2FUSXSc6NhdsN6Zxi74wK/2gHUwc1LBHuYF1Ar/Z2Y+tJYIFM6y3iBDZ3ZtMCaNqAM53DZ+vANZmQInAO'
'hpCfa4r8QmM/NDvQ2Pf6Je8Plk9jH3H6vRB9GbYFuHMWTYN7vU7hdqW3Slmw7JRXmkDdd11yMYE3ybwOjgoVVPW6t9M65GMtO1/j'
'OYJlYiOalkGj/KEZYCU9udeCfuKk8sHl+5GtV8BBDKL/sPM1tIXm/F3fi26KvAEZqU2CZHC18tNIQ4wGe2h+6EbKK9RdoTpW067A'
'eY0W8xEOR38a7kixN27sb9lbASAFlVPXg2ZI4fKxKUiWIDi6QYXmIWElGe9opHmlQaIvAS1UGYcPWl/DfFFzFOhZLN5l7csNRp/y'
'jieuxlNU6UYsCVmLNOIPb0ZdGvKgw9BSo7Lh0UlPBBuL6oG7GRZgYng0OW2WEAIKeT/HIqRphfE0PwtkK8TC0L7C4Da53xgSSJYz'
'hR9oNTSjOpq6kAvCRUfpbxtNAC7m74PgFskFwlULcE0IuMMKFvjCSeI4hTxpGmIaM6xKXzA0UlD+sFyBA1b8j3fcX9QOW6aBtkii'
'O9xoQfGScB4bRufvTfJeWPpFNvTyqOxl5Ez3b9JokEFYZUXu65bwYdNF3gL7ExqUppHA8tqCILC2seDu9iOSs4UXwCeQXw+DAlOK'
'1REaeGyiKeQbCxPa0k1UtsF3mOcuNUGhYkCSUPOQNwKlOegb0+GEnN46Exvu2DonSth182NswsuL+K/VrL8+uld09ZF45KNd7lR0'
'd/ouY6x8yjxOO32iTXTsLpjEv2I+Pi22DU6fwlSWZCsbmCkz6LwLBpWLPiRksFKE2NNyIpo59VhVcNYdYghlNJeI1q4Ptk8hWQg/'
'El3G1B5be7M8S4XAIK1pnXefNKG7LYCb0YVKs5kfgxKPYpseDBc7UEq7v9xYkxhKq8Qw5OIKJw2u8/te51fZRUWPgAElWNDRbbQL'
'qYwrCXUUtIm3jWJGEvSD9NKqDh2bFMpQMFieIY1/33a5AURHiFjfa5cw0ZGuCSBPGnK4dNA0gjXJbsIzoLqaWt8YHIj9kLZsMp9i'
'SV+FobTVfdbtj4a6C/KgaMNiVniAmMAgUIA7Tnnp8l2mUKr7t+1gJOxCgKarX5xKtd0VP5pE7hhFsKgBUrWMDm06o/fw44TYXeFs'
'DvohAPFlIxHhXJIbzdMHfbbTBqmCsgj2KUzSjTafrtM422HAA400mZr8crjdoReGx2x/T/k9lENNZ3fjhpTQ8cwJ3Vm8zgf5ISwL'
'uS+AYvF6XgvrC3pk5tynAJvL07ahUfBQCmEANVHgAU7SlvEr1dzlZt1jfditGrIIt7DkIS9ZFlz8DDt373ho/yVgTb4dsQ1Kf2kM'
'Ooe+KawqfmVFQODCVhkErWJSU3gyNYfk3RWubiJSDNJJTrPgNo0lCoQS/fvrv9sjfod3eYTWsa8I/ld5XfDsPF/Xvkfav84Pt6o7'
'1Cd44LmADivch7ffbcp994zYp3CMKeywEJgMGla6hI7DPQH7A+N3BdqSv1iJwtD+KK/vXASCbfpoVMo2zumzNYXpOIyY8u4gavGe'
'oCabBuodXhrSvLfffiHMs9RIKg+Js3z+u2oBpkGE3+WChTTohN9nwZtGc/0ukiXPZ9g2bfavKva5fHCgBWm6LaH/WC3r2HnnBHRD'
'wPQGOTLzsToUGRXMXRUD49UwqIrhl0jkxyMBdTPkMRdtV+Lh3ZhOhVVIyUdgO3TGeGafIYEpo0oROD4u3f8j7Dm8AAKf9PW0Dy5Q'
'Iy9RoFBygscIFSlC1hNDYrgno1H3T6EVSuCd/ki8zY4tg8dg2dKmpnfJWImF91w/BSTwIHc6N6kAvIe+cltcjt9tGP/ahuWz6f7e'
'hvFszXc7vRsx/2u+Jp7vw/cIb9K3XW/DDxCjLYJBaELiNnu25cfbNyb+Et6cNaMIGNNNix8oGTeKbeA6ZPzlcHlHGmea9EdbGClY'
'JisUBRqKmlqMmfKy/W4zbhsH6XfJHlDzYucf73xHcHBRnZ77kWffix/vcWAxONZW5d7f3nX5Zfd+TWuUvAYbWUCBBblyE06acyHN'
'lkehM6Z2qYw+h4Jg50zejOE2ed8YoVLf0Efo7nBTiVYdRTtTw3BLotcwBnGt12On5iKawUjnkNSBwwXJUOVYUqI9TI4hD8oWOd33'
'qdngfjf6UF7bijJr2KOwSReYlDiOMDdpRqJgCoaG7G+6uGXZ1JpsHh7k4DwTDEimTBGHY1ka99xfElzDPt6QqRFW6iJj8JQmLSF0'
'UGa7B5mSwTYWbMMYH9h6mjcSRnRh+1GHNE0HQxYKD8tp6RzmdMFpmhDXtZs+dA7PKzXl0iDYIhFVDUZQSG0ZU0Q9jiTtCls+Ui5Y'
'JZa61D2h+FVT+Dul3hSOzmlcTVrJQ+4uYr3wNfhwGAISnHCDP69vOMRtCC0uWIwMjnPgYOqbe0N8zAEkOu5NOpCLVVc0eYtBgpOX'
'sT1nRaodaaNzJ7yQTkV7g4NczAjTwJQW8gajgGranAmejkuJi2JejINBtDQ1RyeLTW4ipHIOMFUCBkLu8JaLuylrj5ByGv5yRWIa'
'Ej6OS9zOtph5Da5odwU3QvGix0RaakvRtOkQdJd4ECWj0i6VwZN0l1AzOI8cFDEmqPGlPSuthikJ0ld2IFtnB2gkfXzfJkfyMJq2'
'h5vhDgR+URyaTEhzibcBWlJR2AQCAO/5+X7NVzBbDHkORvxaea86AiPpv5oXF0YE4VLizKrb1GKvVz2Q66n4S5FeUSukbaAz5bOR'
'EdY+lqqYzEnZUsS+qepdK0LO9HyKAHNN4hyYboXENXhwOFWnD0vbQ9cXqj5ksW5FSSCmCHb5XiF7KIger6eR47AsFc5hl8SGKAkq'
'Q9zJ3BiKB5JwB/X5PONta/gW6OORshHdZ1D1zMY7wnxaDjSiA+jcKu7MlR4Szc9DggjHr7oMw6IgLI5p7grvhPW5itlZwfcjdFaT'
'wQP3uWf8ncMP4bCF0fKlGQ/FmTqPhMdHMwVj0iEH+4hFIoyHgSVgfxhc3Yev5Gx0WbaY0GosHsIO3x/FgPh6R3UIUz1cqDyIEwlc'
'dEe1xhP/x+QaLYclgYuO2EpwPMQFLSI/TQkZhgFD0fjjKPzmcpwPh4DgkjgrWsiSN1P8Pvo/0CFHwbbIQNq2BIWePdqhQ1Hd4LP6'
'6yNLgMiqQlMchaMlvpqtCdH8KPHuSA9PxlDYZ1T7sv1BeuAtFMMfYqQSgxOg0xUq4dkPW0oOsilAi7Yxu09OA52PY9uIrJi0BLZY'
'DUekDcTFIXfg7h+730c7r2uHgbyh89k8mJ9FTYSahs7EK4FIN7UYOuBNGbcRX9NiMEQtwwgJqdaywRRzZ+YTOkbNMankgBriBS2s'
'K2Ry5GvJaDiOOg2RWo98MA724UcegunGUL20BXlbYrmc/VoWaLRb1OPzfFiGfMvoSRH0ayaaX4stPMYXFZpuboO+DxV5+WAI6G8T'
'Mxbq93Bf49nBFTHmZq4IZ3IJ3uL6wPAfgjVNHuSzJREU3WI5TSOTS6jOMTVuOdC21S7bxtWToD+hMbIdKieHvMUqU3ySQgGGhug7'
'h1FnPEOXKziLo+4fB5URcaGhuO1tkyFlbsV760UyHMe1eF5DY1W9vnjs6opl8snZ71e3w4CpbKQPn4x+2WCF4g8TdKQBC2kPxfes'
'x1KuCQY94nbIwqG2cEOiXchBpeN3Z1Shhw+NkSSAoDxbmlCiTQi5ysSmFFn2jEOUW5I6mmZt0KWgFLHs4eEzROcYtOYJA05PZjFf'
'RG2QdydXshn6PLJyYO1ITiiCColFSK2SDFunrYGmU4QO2nnBkQdsEo+ka9OTN/szpZm2IuPUiCRgI22jcj6bGI6PDYNJRBmX4I9h'
'zOjxgM6P21CcfhnI+/mMRcobyRF6qP+Ex4+AuyYATzZErzYZ1bShQXJkuWY6Pz2BPwcJCLiSvSTDrogjecg9bSXN6tBUV7ESAfLg'
'OxyjiVn5kYcocRSsotYTuaxVI5NeiND+ZnxGTzq3eCuwnbadOgeqRa1XTFxY5V0JXdobFIwMs8q1UOztxS026cT0gTpTEMAaTU+t'
'k9Sp/V+l6LCV8WcmLI6Jrk+nfTWrw65XuP/y383FZ7NFfphc/GZl0mQ1+CpuxuV7D+H0vF+RZ21DoYryKvCl2XJp5YmMUdifD2LU'
'jBi9kGr5C/N5saP2ALL1g/y0BxNqD2gbH4Sp+Iz6AXzLA9fSeugOZW+szVZItTEWSW3RTIMU+QknHJNTSELrPMRQGT1rt1HEamtF'
'2RxYslvhbYXwtwgBsp6O/7atQCWJsA2SlG2zkhjeFFwAyC+bnVaZclFyqlPXdRETnqct2kbN8Z27z0jtFogTXJPLeDHtDa+RULIA'
'g4NHGJmiM0Wa7CgAo/UxM05Oi3LICFnJ65Snwj/fMJZZc7SWqueimFrgkEYXzNXlMIF6o5SgSlxVXqac4F0UP3xdQs1XS1cE4lpa'
'j6c7tsGt3myYGHtnPEPcTBxzjI7iPsM80xuzmMw1TdLmbpIJzibJsTQS0I0QFJEL2J6p8kdsFQqVKV+bOmWK7ErppRsOUc27mPJg'
'sSfjisanu6oHvnKoS6gVB/4HN8UQsxPfK3ZYmStydInAQdHm8JnHiO2Vl4tElAZCniCCAOMM/NLULf1JdeBDoqFMYsqw3HDeymIo'
'CSuXNLlNoqr7NgTMU1Mxjnx7njP8if8kgPyFm/+fGPkKkfofYiQB5/pc8x+C5Dg9h4jp+WlUO0+h2ae5pjZqGkYTtzjZQUYWDsGo'
'nGHPToMedD4dcROywSS3IYmiMB5tKbL7jqzS4TvDDDpOLIEfHfRz5R8J0JoyrpZ9TCQ0JSeEVBslo01Lh2dbSVWmkqWflSwBAsLL'
'BpIZGADIGSpStIUxDMYijukdZulyA4q6HLARK71lsRkkbrcY3zRkIGKWQz5kaQzfZWhJboN8w6SMmFbN4jqaPNstWxvhyi02qYjL'
'THf6EoBJOhiJeh46xuIWLBmGWKbn80qAUvl5FAWHKGo3ZfWoEZrdxWYfkccpTP4IVmVLxPPNqHFWHI/7VL4/MlXor1Hw2EYDuU4j'
'bMCClP4jbqmTDoqIrH5YeMwily31eg4DOUXByqkFDIPRYXwxwbWqcMWmS8HVDiF3XqIxAcXxRqEKPdrM7CBC2BQeoXFRnC9wSOE6'
'jrMPUX4xmYytD9neMKhxkZLmTupZRVgIkCs3UwyJJUZ2buS7/5ribeF8S7kOVeEcKhtFcla3hMs4m9IFD3muxxmsuz3xPL6eZQZX'
'iHweJi8nDGsIZDmRDXfUbcb6OeLCfhVNA0PH9tZChoZgOsLPVtOEXR33gsYuJniy32/aE0S9ncspi6h4h4f025bcHyPJhcSDpvKr'
'ZNtux23hfaykbVTFUmmkKi9rKDcJ31RRfhgewKTRZnSGqSylfZzn4EevCgPU8nASg7ANnyndbDDo08buby5eoVv4wlR3aNo0n16M'
'/m6GGDcUFdQxLK5QHEMyUtHefseQgXhNWt1bJxOqc2wV1FaTLraWHd08ZVjrr8vUCGkB0iOcALFFwZmmZC37aLBMdVernq15CYma'
'6tQxDC6FZWpMuHy6DuwNhVYUDgqNBjcy3KXK+cokDsBfnWJZGbbVoyJ+2ND6oflT3clBd8e8EmzHsPFCq4J8fRlacORtuNCHNtox'
'6HXSSmFsULCl52I68xna0zTUEGdQNqTikA83H0zT5cgK07qZFrSML4TZGYr7S26Q8n+048dKw2hXx38gY0RvCofnyOuXM3QsGqYT'
'16jI6/vcXVKPSXZyPld94jE8muavQwLKxNlOnlNyxXDMpjhvsGghd2L/OdmHzFbn1mP3zqbZPnYDi7OJhhRlTCvLaVSuS0X1nylt'
'QT3tRIOtJHMZgMwHzuzluh5eubJVpkw/bML7Oq1I+3GARqhtRhhhSFokFWVcm564TNqy5Bd9XQnt8ose6HLQ3ipaOwRExAXTzHCi'
'q/OOGBsO438Gm+YRpmeuFE8vn0CfuZdmaFE7Vw6Ak1OFXzkc1J3cXkjpY4cUTjB4W00fn+KVh6Phtu855UN44/GCbOLS6i7Kd2jt'
'FecOvDE5cvHeYj+08hf7Sk6aE/K74GJFvw+9sa2IPTYg9pODh3yd0gu03M2lKNukajuzdmLIDKMjWbi1J2E5UY2E4hAiNZ+nZAZw'
'gtVkSRblEVGMqGYA0R9sMSLDfvKr47tCjYDUl2hne+eTVz95OCLrLCHmkouiDhFGGqk0SBjf2W5gFwdprFDv6HfVlZAbY7rRSmUl'
'BGmLzzDtKTLJbDw5GdOZEsfha4YE9ZTTeesM+T4pFUcWsPyoN2uzPmkHRH9N4za364leO4SOKaL5YObVaSIpdtNgRFqnCb6781Kn'
'5yqTYUi7XtuUquEsgK0V75sefaXUYNktVYQJRTG2mGJi3neq52Oqe5tv1n6X7RglEYazX0tVq/+Q/8LMkGCaAy9h6EZUbIwdblWd'
'RR2CNJb4HPCshOyLsj0+LA/vE4ur6nIlNZzBahu3Z/q6cUBrAWrjQZkX1nS05oeT1hqR7GQZTK/5ogTWmunQ5fEcmUfxPv10rlZj'
'5QGsDWoCrgAYjh5EFyR5WcfJLxlO2nfCsBhihHoZPMCIT2kmugOGqJ4c1v4bmUPq6iLx5pQqgZ0sheVs/eMHun0aTvxMfnWY7G9G'
'InrYxawthoSy6SCn8E1ZxpMQ81CiRpNdsemLDheriP6koisX4bwAqDJGt8w1MZDWy/ha8TC+HA0JEyULfbmjcOt0tqXzFqjB4Nco'
'SnGnaQ0r+OIekep8HEuuIiRnYlU1R891XJoSKk0ME3o4beu+UNcUtGgGmZg2uycwu5xFyVxZZccvhz6GUhAgBydBl+1YuLUd4lum'
'vKzwArJtfTc494YGW76JUuGO+np8WxGdVrwpzWbiHcOn2yY9bJvqCVdX0b8VbpbUZnbF7DnFIT/AhKeK06OAGgsYULvQilCZIOWg'
'pCxW+Bd2Hvzt+RIEt+7E1ByuOjpZY1lfmqnu1BcSdRViHMduqnxlpeX3rB0CZoOMxsiM7cxPp0WkZPhMNO22gYrSAcL+dgkzgpSd'
'Rkz+w4G8z0luvP2syrAK+qEcXVc5qtobkbwC+96zPRVUJuMtw9KxTMN6ju3w1ZxmkwUxkpt6dyiALeta5P3IKNRWJZYuv7F6yqFx'
'SpghYpV9XLBIUC9TEMWt3zbMcgkdO9Gk7eCOn0TlYZ6xE4qmxNOqXrdb1K+aWX40BauFVXW0a2T2cgKkDmtWcV3meAoe8XWK2dRZ'
'4qR548yMnFRFRAmpiCqvnEcblNsNLC0J/Sm1jud3rRIn/NF21i65D0go1ybFWLKDzmeHNKv3YhaZCAlKSg2F9bnIMKZMc3QO68hj'
'cvbMklhZEUFxKTpk27RzP1BYYsRy9K6bPODIBTf+dO7LMtiVSbV1OzvZXLnpPPRq6s9+8IrtsSK/vjr/nOd0J70X7X2SGB9KzpZb'
'0cRTJFKrEPtgvLwLL7ON6sQKmkhM25a5QmuqEfGi3WMSzZTRSgb7Sqea4zllS08GYbqyY59c6GIOgBOUaE6YJhc2Hux0c6Fup6Tu'
'9XwOKxLnDHPQiis2dCe8ZIQDKDDDwhiQJ5OwKa25LZt9RA1WFaytoLSpp5DYzmotFiVN1OIlDuwx3GmOw5nOqGErcznMrPpK05Tl'
'JQwplG+P97MZzR0uriPC5nBVsrOe5D0xqUMuZCNdAPef7THiumTIWQ/xilBEW0qQfYvB7F86YEfSycyFhs0yJYinzJVJyRr+REEY'
'zCDEQGhlNsH0qnrAM8OlY7oT3NrDQydg7RzBhPep3y3xe3U89bMLtt63bbtzGVZjiH2oCga7uqm1m+HCJt5MKJNQLnz/DEF5Uh3h'
'nFNquRaIKugINQ/x67axmYyJB2OAbp0byw+iHP5ZXFlC1T2Ueh8fKv0SoWKFrXMjBFuy/vDeFIUu/sHlWFyezYDbZJpwGBIN0QAY'
'WBAsuHUOjdfbVC9fJGEOkRSrXTAyNe+DylFTRG7Ksa+KS24nYBZvsFhKd6k2BRyOl9ZYMuamg3MOd9zzG5NkMidzir0pwC1TAKwE'
'Hr3h5UFPQPHmd22IxGcCZMrFZityOeA5BLNBRPRvVSBs7HncYjzRLFtbcawFtlM3nRoTtmSP+RXChJfTazibhlOULIVPYTq6S/NU'
'4oK6DVfCluWq6wgguDQdtOfJpHEbyE0VxhI0Oa6UIIDD3HpWvVCVhGmKci0GrTHl/8o1nJmFbfu0zLcQDGXRsiUVJtRvh+NuP6br'
'jTDvSIar5KRKw9haV/BuPU1Xq2uk6WVk14/tKjSqhqfaBwyZHRcqiacYAXWTb5892sptCmUUtp5R8U6MPUZi7Jq9SHhp7p/rZoVZ'
'40xG3oaYuop5HBUw4ZYY+03lHdL4FBxyfJUOa9b7NBTXDdUqY9fkzUNvSzUWlkErc3JHM8fRoT+lVlARDKHtWD5zPBUCttOnECvg'
'GIzyqK87Ksf0j4in2OH6ZLrB7G7OGu9K8y0pErdrpFgId7NWM712usQpeXUzCyLUT+3Lxc2wNI7djmeoTsuWfT6188mMCNPLuqkQ'
'Xa5pls1kNTmXvlzqA70XsxWLoIUh2vc5zyzFTmYhbdMuI1yXvnBbSGmFa9lMMT0GQ99TT7DNluyu21GN229b1uTWD4FQlI1KFVxO'
'EOwulBrVVSDpZu32s9wiR4tsC4llypVqraaKr7rWEUUHszyQen6VysGZZ1psye3ysNAuLe5eUd46Hbsvz2Rag21BBIaRVnsSbRzb'
'7a68Q2bcUSGidEdpGCw7yKU6m4N1Ldqws1VplJ9hVE9w1hHuv2QFVJeGI4W81Yc3lHp5Os62bf3tp3SNbACRALqC76U+FMtq5QJ/'
'cjjIokoKL69L5ROFt+rVAJ8zHkR3Pm/x1e0ikd2axJy2qwW6kc46noEg46o9I0EtaOZNd3k44THDu6O4qsVwFlKsx4fqziXGTuPq'
'MEpi7qhisCocZ5LodpliO+Euu8e2cXEnY+Ieep3wohyVkRCzSbpJQgoZr8ecGOgqJ9+M/dCuVWyXRQKXOZndRmkMVemUiyPkRi7K'
'+iVJw4VZZOBmcdHpcJFLk4V4PK17FMJeeNqx22il8M1P3YQiq31sa8vmtCFbAVvF2F5GeVV13bGeYgVLoVPxtqv4LMOxveJMp25x'
'YX+/PAHRFU5KpQXA0hAuVyA8NytElbDrnu6tTQLOs6EaKomu153lRJVqVk3IVzy3u4D1O27b1ZZwCQp6Oq/YT0j3okb6Cte0eFaH'
'yl00a6hNFNJZmyJUs5SOXL0dT+JUddpCVe0ocI83M2dg6h176EuA0szisSo85gLEzvNy8Q5GKaaTMZJE7uoAXVkqZZs348I408Vg'
'lYFJC4QUPvXrqP4MHSYl6xTKKEU5zOBfX256USil+XtXzECqG6hdAtTs72hpyMUT89L56YzLkrUzjNnH9A49mcieq4Parn84e0Kr'
'hovSzPGWISa4F06kmoJEIl1wb+xmppr7L8QN+U4qtpaLt4k97lzz4nKxrj03vrn03GDyu6qAxiMp1qdpZcQZFDfZrlJkFLM2P1PJ'
'K6ZSg7bxuLGF9sSnrBarT9hurTWLJW3xS7hImpIU5QS46PY5clJ88bAhurK+UDU/WGUhl+EiKayxDQKFQwd2l9arXB/DuzGVIRL9'
'G0qOVEGXrDYisLVIlk7XGanzKZZmotMMV5lWdd3BBPGZqZ1vfUHmjDN+Opzi4oQmRfBde6Dbsdks0jgSC5uOSElGnzcSIdNsygMr'
'xtJUkTidsW595ORReZVdqf31Nb0qU1dlEylCOFys2TnO03pgqKLdKY7VS2eSKiJ3vCsmTckNHsVwHXiiy/bjT5LYWI7EgCrzr40x'
'R3sC/XhWWcCjv8bucX2PEClp1If9SCyjPjWRYbUcU4CL4bKdpfL9EEu6/8Nu3jadGIbsjLdggkjgmsPVTuRZbXF0536RmuqU8Kox'
'PyzqRuArK1kNlQkIJ7PP4/Xlidv0URdB9u1YH2Ngmgu+don0/WSXKX/NhAFUkVU6IA0AcbtFSFEyXXNpjZq04+Mqd4oxwXzjfu6f'
'LPiiWm1iYFH8MSGxZCDCoq3KU5/b5p5KXnXVicQ1QLB7xj7D1Tm0bmWl29Rq40ns1o8GuIp6s9XoWB6vGS49eWhnzq49a2trS++v'
'9goV+nmZfKBEhObdl3bjcX2TpgRAukPxLeDafi43RfayShZvVrpuItiNyLgal3Fz4DKk/Ml6qHI3EY1xJqZT+pQQOlxdV7CQDGGt'
'5GaShL2khxPfumvjDAOqopvbCBp2kcUHPW6ySOYo7soZhkRBLTW6X8pX96OGfd0QREBI91G8QRbcbA84yKrfBzO7VIZtq8hPd3mT'
'TjdvN9dvcmGkMvIqRzSyhn3Xs59MVRrPD0hwswWX+ZSZHdUVjW1idbEgYGQU7q+hAUzz5yj6PV2ddnfb+GLYbmMoor+rUJ2pdUtC'
'k97OklE/y4cIisdpLBoerjnuX17Q83FU+s+RiqR+D5Mssh6r68CBObHcVmq8yqOH+VBDMQLzWKtc5MFUHbtE/lECBVxdMLLTPSfq'
'4OUZr4LJqE83NFCEbZKClIQ3ZWrMT5BlHjvNWUmZWff38CfhtSotLvzDBIKuFhFSlwNa440mVhk1WfOrcUeep+rwyHJ33aWylGFs'
'EprJfWc5bYVehlYlpVLJWmXHeUjiT0x9nIKzLKkpzEUByIWbTFtql/dnF1pTvVnHSxyJ1Y9+CIGg/X8+OURDjuFRIDAU5JusH+OF'
'mlzFwroYS/qGBfoHN3QIpJ8s1UEFFq4N6mp4n8JhXWkRxnp7EgtNRXZCi5nKYaHmGgfHa9SVa5b9oMUEOuUSFO2gql97OZLoTHeT'
'+58U5mNB6HIgi7UkX3utkdfU7BLht0Ra/lhK4bTLcVmmd/X6WoLNQUjlvrAcNIUa/cnp6FbzezKcRMlitGkvpx50vN0uF3PMelrm'
'ITbDQCHzZTvWO5TWo7BrRjDknFt7h2sJdFneNq7uoPetsuX0wdm7JdavcO9PCtZyTNU/DNKVurBYWN3RA1WvK/Wpm81ZassF49Yz'
'8iraTmCqTdvoJh53ucKeHizlHIQmTb2OfnlElRrC+cbktTRn4hbx8Zd5a7t/SE+S5NslFrOvx3Wmxd/dZnIVoRql/9V5cp02DLTP'
'sqG8iP1YICZHY9VM2YvT+qPNN6GpehlVIdUsMVcg85nVoqWSZGs5wKrckL+cY4N9+aH6z75vm29dnJFZ1tspFl0ll/TjA7U83hyj'
'CKeZxyVPO1yxfIkhuTRUdKNVs3qOx8mWCo/In8oRMYGZiJ/faUJyjrUpog+cKFZNWV6t4gioJpEDivnjCUV+5RrPTxF1/5pIsScf'
'fowYv6yG4arY1YX4g+tiCcNt5lNmncjt0gThavI2+ub0T1/0tzT2ljfI3S7GXndZe+WtsTJue2qSoypXf4JdwwlV/r2Iw1T/Wj8L'
'qrzu6dBq7xorRBN+JoCJNigsLkuNyzk6AuBMN4cY7KLME6KdzhPutkH7r9lHPNo0Xj4tUXiJMdVhbQ4/76xM/mo0vC7v/OHkXsom'
'5b9oqdRkNWjqRNtyyKuQGtPt1KvEGYPDVeUuD8s8VMKU/wOQzuOiF24AAA==',
'H4sIAAAAAAACA0VUYXIuIQi7ED8EQfQsnd7/Gi8J23mdOvutKyGE4E+7/fws+/F89sLCw7Lslnm13WvLPNPcl92wU1YXG9ciwrzb'
'fOH8w+PMOljJ3/i0cXSX4vsy1hNoe1nwZCdA8Nx7wLhHcC9FLWFdZnAd4msvK7xdJsSxWATuY/kl3gMJTvzmAbhmqjcIrYouTqcP'
'PZSVZJr28I/PzsSOGH8GhnfbQTC2vVUURJg01Of31yQdznqAz4FCORVAA4rVxOX3w2RACdI/9shSGagHd2OtIb4mZeEQS0ypkSGu'
'EglowYDwTzzCorp6IzCAnsrY+qG0WSqS0veXahoGIozbOFOUnGIwFxZqF923B7eocqqPfickUEKT55n8tQ1J2TT0HHswCpXGCx81'
'tVDGUjeoH6LGfwuY8kOD5sFxLiQRrRhtEPbYn1aV3H7PxLPV0wCxohGeNOyQCAIqae6p6oPOqBgl7ponKdJraN3k6K0KXYiLm2t/'
'Hp2eUQJG3wHgOYpJemS9v66SnEhejZfDZ9rDO7VVJSCLUiFaMA+ikRwCFqds6cGFiCp25M95OekIy27jjZ1YU8G2u9TKLTugFKXH'
'Ph1OIWHawBhgnjAXnObNBjwRUEtrrNBsB8LVva0Y5yDCllcNWNL8Xc0HTUMxMQd4jT0jI1zYGTYsFk9YwLAr/H2nbNd01iwOUn9j'
'wQmgPaBRDQvuYKwIy36w9Y8DjFIoN0E5PQholLnyTzNKT83AiQbhQts1YTkthixMj92X/+eLi0x2j3AAv0ckOfQ0Wc1J+p9+a4HT'
'k6H6fZ6vvyt1U7Cnqw4XByVsSY7rKlOTKish39VlwBT0Ufl85BW3Z2CDtPOOXGQU6gTvF3oLM0uzPSkPf0MTXmIp6fERGvadu2GI'
'Um75AKrx7x9c4BnCJwYAAA==',
]

def check(condition, what):
    if not condition:
        raise ValueError(what)

def bank(marks, cap):
    return {p: set(range(p)) - {x % p for x in marks}
            for p in range(3, cap + 1, 2)
            if all(p % d for d in range(3, isqrt(p) + 1, 2))}

def verify(tree, u, menus):
    p, payload = tree
    check(u != 0, 'uncovered set vanished')
    if p == 0:
        ids = [i for i in range(u.bit_length()) if (u >> i) & 1]
        check(len(ids) == len(payload), 'weight dimension')
        check(all(type(w) is int and w >= 0 for w in payload), 'noninteger weight')
        def weight(mask):
            return sum(w for i, w in zip(ids, payload) if (mask >> i) & 1)
        budget = sum(max((weight(a) for a in A), default=0) for A in menus.values())
        margin = sum(payload) - budget
        check(margin > 0, 'nonstrict weight bound')
        return (0, 1, margin)
    check(p in menus, 'invalid branch prime')
    A = sorted({a & u for a in menus[p]} - {0}, key=lambda a: (-a.bit_count(), a))
    check(len(A) == len(payload) and len(A) >= 1, 'incomplete branch')
    tail = {q: C for q, C in menus.items() if q != p}
    results = [verify(t, u ^ a, tail) for a, t in zip(A, payload)]
    return (1 + sum(r[0] for r in results),
            sum(r[1] for r in results), min(r[2] for r in results))

def replay():
    for k, w in enumerate(WORDS):
        cut, listed = UPPER[k]
        marks = {0}
        x = 0
        for g in map(int, w):
            check(1 <= g <= 9, 'invalid gap')
            x += g
            marks.add(x)
        gaps = set(range(x + 1)) - marks
        all_phases = bank(marks, cut)
        check(all(all_phases.values()) and cut >= len(marks), 'inadmissible')
        pick = dict(listed)
        pick.update({p: next(iter(C)) for p, C in all_phases.items() if len(C) == 1})
        check(set(pick) == set(all_phases), 'incomplete upper phase list')
        check(all(pick[p] in C for p, C in all_phases.items()), 'illegal upper phase')
        check(all(any(x % p == r for p, r in pick.items()) for x in gaps), 'upper gap')
        phases = bank(marks, LOWER[k])
        forced = {p: next(iter(C)) for p, C in phases.items() if len(C) == 1}
        left = sorted(x for x in gaps if all(x % p != r for p, r in forced.items()))
        menus = {p: {sum(1 << i for i, x in enumerate(left) if x % p == r) for r in C}
                 for p, C in phases.items() if len(C) > 1}
        tree = json.loads(gzip.decompress(base64.b64decode(CERT[k])))
        u = (1 << len(left)) - 1
        result = verify(tree, u, menus)
        for mutation in ([tree[0], tree[1][:-1]], [0, [0] * len(left)]):
            try:
                verify(mutation, u, menus)
            except ValueError:
                pass
            else:
                raise ValueError('invalid certificate accepted')
        row = list(map(int, w))
        d = len(row) - 1
        for j in range(1, d + 1):
            row = [abs(a - b) for a, b in zip(row, row[1:])]
            if j == 85:
                check(set(row) == {1, 7}, 'not shifted j85')
        check(row == [6], 'wrong apex')
        print(d, 'excluded', LOWER[k], 'minimum', cut, 'branches, leaves, min margin', result)

if __name__ == '__main__':
    replay()
```
