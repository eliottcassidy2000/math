# Two genuine prime continuations with the same parity and cap-three screens

This answers the [last-cone question](https://app.slack.com/archives/C0CR5PHT4LR/p1797319812039609) for finite genuine consecutive-prime cones. The cap starts at depth two of the half-gap array; some original half-gaps are greater than three. The screen is the standard centered gcd/range progression clipped to height at most three, not a report of exact caps at each cell.

| Consecutive primes | Half-gaps | Row 1 | Row 2 | Apex |
|---|---|---|---|---|
| 89, 97, 101, 103, 107 | 4,2,1,2 | 2,1,1 | 1,0 | 1 |
| 211, 223, 227, 229, 233 | 6,2,1,2 | 4,1,1 | 3,0 | 3 |

The entire parity array is identical, since the seed parity is 0010 in both. From depth two both continuations stay within height three. Their centered cap-three screen reports **{1,3}, {0}** at depth two and **{1,3}** at the apex in each case. In detail the relevant hulls in the first column have gcd of differences one, odd Pascal bit, and range at least three; the second hull is (2,1,2) in both, whose centered cap is one and its parity even. All entries are direct absolute differences, and any integer between successive listed primes is composite by trial division.

A longer match includes the seminar's 389 window extended by one half-gap:
```
389,397,401,409,419,421,431,433:
raw 4,2,4,5,1,5,1
depths >=2 = (0,1,3,0,0), (1,2,3,0), (1,1,3), (0,2), (2).
8167,8171,8179,8191,8209,8219,8221,8231:
raw 2,4,6,9,5,1,5
depths >=2 = (0,1,1,0,0), (1,0,1,0), (1,1,1), (0,0), (0).
```
Both seed parities are 0001111. Encoding a candidate set by its hexadecimal height mask (bit h marks height h), their identical clipped screens by depth are 1aa11 / a5a1 / aaa / 55 / 5. Thus the difference persists even if one reads every centered screen and parity within the later cone. Here the two possible apexes are 2 and 0, both genuinely realized on prime data.

This is an ambiguity of the specified summaries, not a claim that identical exact integer gaps lead to different outcomes or a counterexample to the anchored Gilbreath conjecture.
