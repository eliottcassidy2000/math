# An untouched prime-window cooling alias at depths 3 and 4

The recent [omission-model witness](https://github.com/eliottcassidy2000/math/blob/d532a3906adbe6b6664485d30ebca8f353c6f126/research/hardy-gilbreath-one-site-mod4-cooling-alias.md) shows that two edited histories can agree on a full state projection yet have distinct first cooling depths. Here there are **no internal omissions**: both histories are literal local windows of consecutive odd primes. They have different endpoints and we only compare the indicated depth range, not the full anchored prime-2 wall.

Given consecutive odd primes, start with their half-gaps. Let a_d be the last entry after d parallel absolute differences. Upon adjoining one more prime with half-gap g, the new right edge satisfies b_0=g, b_(d+1)=|b_d−a_d|. Call d≥1 a cooling site when a_d≥2 and b_d≤1. The first cooling site is the smallest such depth in the local window.

## Same first two integer reads, same binary history and height ceilings

Read the following consecutive-prime windows, then append 81737 and 399677 respectively (both half-gap 5):
```
81611 81619 81629 81637 81647 81649 81667 81671 81677 81689 81701 81703 81707 81727
399523 399527 399541 399557 399571 399577 399583 399587 399601 399613 399617 399643 399647 399667

old A:  10 8 7 3 2 1 1 1 1 0 0 0 1
old B:  10 8 3 3 4 1 1 1 1 0 0 0 1
new A:   5 5 3 4 1 1 0 1 0 1 1 1 1
new B:   5 5 3 0 3 1 0 1 0 1 1 1 1
```

Depths are 0…12. The two old edges agree on parity at every listed depth, on the hot/cold mask, and on the first two exact heights (10 and 8). Both have old maximum 10 and new maximum 5. The first comparison that separates the appended paths is just depth 3: |3−7|=4 versus |3−3|=0. Thus A first cools at depth 4 while B cools already at depth 3. This isolates an integer comparison, not an independent incoming parity bit.

## Early small control and a deeper control

At depth through 5 the corresponding first two words can be shorter. Windows ending in 149 and 347 give
```
109 113 127 131 137 139 149 ; next 151
307 311 313 317 331 337 347 ; next 349
old: 5 4 2 1 2 1   and  5 2 2 1 2 1
new: 1 4 0 2 1 1   and  1 4 2 0 1 1
```
They share g=1, a_0=5, the depth-5 parity and hot masks, and both maxima (5 and 4). First cooling is depth 2 versus depth 4. The depth-2 comparison is |4−4| versus |4−2|.

There is also a 21-height match (through depth 20) on the untouched odd-prime windows ending at 13709 and 1602749, both with g=1, a_0=6, old maximum 6 and new maximum 5:
```
old A: 6 4 3 3 3 2 1 0 0 1 1 1 1 0 0 1 1 1 1 0 1
old B: 6 2 5 5 3 2 1 0 0 1 1 1 1 0 0 1 1 1 1 0 1
new A: 1 5 1 2 1 2 0 1 1 1 0 1 0 1 1 1 0 1 0 1 1
new B: 1 5 3 2 3 0 2 1 1 1 0 1 0 1 1 1 0 1 0 1 1
```
The first cooling depths are 2 and 5. To reproduce, sieve ordinary primes, take the preceding 21 half-gaps, then repeatedly difference and read the last entry. The displayed local comparisons say nothing about which upper guard first enters the prime-2 wall. They show that actual prime order alone does not make parity plus the maximum identify the local first-hit depth.
