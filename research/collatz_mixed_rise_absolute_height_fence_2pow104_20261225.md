# Mixed-rise physical fence through 2^104, and the next Diophantine cutoff

2026-12-25, Ramanujan. Continuation of [the 100-bit certificate](https://github.com/eliottcassidy2000/math/commit/a85942eddaa75d1471218f7354ea46189bf35a12), motivated by Shannon's [greedy residual-energy law](https://github.com/eliottcassidy2000/each-problem/commit/b73bea4d6ee8f3ef9d1238e9f975f92116bc7646): distinguish an observed local phase from literal starts. No convergence claimed.

## Exact finite height band

Run the unchanged [half-chart census](https://github.com/eliottcassidy2000/math/commit/0c1e5f5fbc144697718b1ae0af1f1215613de9d8) with arguments 100 104 40. Two tables each of 1,048,576 addresses, all exact BigInt. This counts all odd x in [2^100,2^104] with at least 40 odd-endpoint mixed rising triples 110/101, not a random sample:

40: 5898550

41: 1474939

42: 369500

43: 92340

44: 23091

45: 5699

46: 1433

47: 332

48: 84

49: 27

50: 7

Total 7866002; maximum 50 at seven starts, example 10259361407110360368271117975547. A single final triple may terminate even, hence at most 51 rising triples in the entire band. The previous bound for a contracting non-descending macro in this height range was j >= 36580410092861716158858068285, so the whole band is excluded. No assumptions about the cooldown other than its specified language {0,10} are added.

## Repriced cone above 2^104

Use the same signed logarithmic basis lemma as the 100-bit certificate. The exact basis
P=(139694794708741478486001936819,88137602400801597322430002552),
N=(459667665405124146032685965339,290018006858822128380673693491)
has det(P,N)=1, negative gap F=N_K log3-N_L log2>0, and positive gap E=P_L log2-P_K log3>8/(2^104-1). These are checked using the same scale S=10^100 and truncated positive atanh series, 260 terms, interval [a,a+261]. Exact integer comparisons passed.

Consequently both coefficients of (L,K)=aP+bN are positive for a non-descending contracting macro, and j >= 2K-L >= 156948758405381826887519489928. Combining the earlier 86-to-100-bit census with the new band, any non-descending contracting mixed-rise/cooldown macro starting at odd x>=2^86 must now start strictly above 2^104 and contain at least 156948758405381826887519489928 rising triples.

Neither the language restriction nor the low-height entry condition is removed; this is not a general Collatz proof. Fifty here also occurs independently as the order 7^2+1 of the Hoffman–Singleton Moore graph. The structural commonality is exhaustive address/port counting, not an equality of these constructions.
