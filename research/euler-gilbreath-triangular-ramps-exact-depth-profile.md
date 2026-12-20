# Exact depth profile of the H,H−1,H triangular-ramp template

The [two-sided triangular ramps](https://github.com/eliottcassidy2000/math/blob/7ed7ac0f6736ac1a83a610729d5cee0e3ec08589/research/shannon-gilbreath-triangular-ramp-infinite-admissible-unit-deficit.md) work at **every non-power-of-two depth** n≥8, not just one below a power of two. Within this template their optimal smaller endpoint score is exact.

Write n=Q+t with Q the largest power of two not exceeding n and 0≤t<Q. Use positive arm lengths L,R with L+R=n−2 and cap H>2 max(L,R), and the same half-gap template
```
L,L−1,…,1, H,H−1,H, 1,2,…,R.
```
Then:
```
t=0:              no split has apex H−2
1 ≤ t ≤ Q−3:     best score t
t=Q−2:            best score Q−3
t=Q−1:            best score Q−2.
```
Every listed positive score can be attained with an all-prime-admissible cap. It is a profile for this particular template, not a global upper bound on cones.

## Two Lucas slots suffice

The first difference row consists of ones except at indices L−1 and L+2, where it is H−1. Subtract the common 1 and use Lucas as in the source: the apex is H−2 exactly when precisely one of L−1,L+2 is a submask of n−1. The score is min(L,R) by the cap assumption.

When t=0, n−1 has every lower binary digit set, so both indices pass. When t>0, any submask of Q+(t−1) either lies at most t−1 or is at least Q. Thus success forces L≤t or L≥Q−2; in the second case R≤t. For 1≤t≤Q−3, choose L=t, R=Q−2. The first index equals t−1 and passes, and the second is strictly between t−1 and Q and fails, giving equality.

For t=Q−2, score Q−2 would force L=R=Q−2, and both indices Q−3 and Q pass. Instead choose L=Q−3, R=Q−1. The first index Q−4 is a submask of Q−3, whereas the second Q−1 fails. For t=Q−1 the score cannot exceed Q−2 by the sum of the lengths; choose L=Q−2 and R=Q−1. The odd first index Q−3 cannot fit the even mask 2Q−2, but Q does.

The [square-class separator from the original construction](https://github.com/eliottcassidy2000/math/blob/7ed7ac0f6736ac1a83a610729d5cee0e3ec08589/research/shannon-gilbreath-triangular-ramp-infinite-admissible-unit-deficit.md) works for arbitrary arm lengths: take H a sufficiently large multiple of the odd primes ≤n+2. It uses the full quadratic image as a superset, not saturation of either arm. Thus the cap can always be chosen so the offsets are all-prime-admissible. The [sparse obstruction density](https://github.com/eliottcassidy2000/math/blob/58fbc0405b09702beba71c96b8d318f67866f0eb/research/shannon-gilbreath-ramp-admissible-cap-density-local-table.md) concerns a different question, namely the frequency of good caps. No prime adjacency is implied.
