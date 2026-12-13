# Single-pulse Gilbreath walls have a growing forbidden height band

Combine [Hadamard's single-pulse inverse model](https://github.com/eliottcassidy2000/math/commit/a92b248f9edaa1722eee7bf09f16c6781f99bc04) and the [marked K4 first-toll identity](https://github.com/eliottcassidy2000/math/commit/a485bd3330807df4fc9d35677b91022bba0829df).

For a binary wall word with its only 1 at time k in [0,n], let M=binom(n,k), m=min(k,n-k). If m>=3, the three largest distinct compatible initial heights at column n are exactly M, M-2, M-2m. In particular there are m-2 missing same-parity heights immediately below M-2. At a central pulse their number grows linearly with the width. This is an inverse-wall statement, not an estimate on prime gaps.

## Proof

Write j for the column and i for the time of a reverse-cone gate. The all-addition height is B_j(i)=C(j,k-i); a positive subtraction spends half-deficit C(n-j,i) times its actual right parent. Thus the apex half-deficit is the sum of these nonnegative amounts.

For the first positive subtraction, the parent values are pure. Put d=k-i-1 so the right parent is C(j-1,d). If d=j-1>0, the left parent is zero and the subtraction is illegal. If 0<d<j-1, the right parent is at least j-1. If it is less than m, then j<=m and 1<=i<=k-2<n-j, so the path multiplicity is at least n-j>=m. Hence such interior right parents cannot start a total cost below m. If d=0 the parent equals one and i=k-1; the path multiplicity is either one at the right rim or at least k otherwise. There is therefore a unique possible first expenditure below m, at (j0,i0)=(n-k+1,k-1), and it costs one.

After that cheap move, let all subsequent gates be additions until the next positive subtraction, if any. Wherever the right parent of that next gate is changed, it is C(j-1,d)-2C(j-1-j0,d-1). By selecting one from the first j0 elements, Vandermonde gives C(j-1,d)>=j0*C(j-1-j0,d-1). Hence an affected right parent is at least j0-2=n-k-1. If the right parent was unchanged, a changed left parent could only decrease, so any legal positive subtraction there already had a pure-cone price at least m. Therefore any departure from the single cheap move has total half-deficit at least m.

Attainment: all additions give zero; the unique cheap move followed by additions gives one. The pure move at (n-k,k-1) alone costs k, since its right parent is 1 and its path multiplicity is k. Alternatively make the cheap move and then a second subtraction immediately to its left on the right rim, at (j0+1,i0-1). Its changed right parent is j0-2, and the unaffected left parent C(j0,2) is large enough. The total half-deficit is 1+(j0-2)=n-k. Choose the cheaper of these constructions.

Exhaustive inverse replay checked the gap on all 21 interior single-pulse cases with 6<=n<=11.
