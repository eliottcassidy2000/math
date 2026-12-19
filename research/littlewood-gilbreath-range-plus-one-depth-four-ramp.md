# Four-periodic depth-four Gilbreath tapes: exact range-plus-one rigidity

Follow the [range-plus-one obstruction at depth three](https://github.com/eliottcassidy2000/math/blob/128297f1c74e3e7766466b14dd5a49d0d3f0dd00/research/littlewood-gilbreath-range-plus-one-sharp-failure.md). Write T for cyclic absolute differencing on four sites. If an integer row x has range at most q+1, q≥2, and T⁴x is constant q, then **q=2 and x is (0,1,2,3) up to translation, cyclic shift, and reversal**. This classification is of four-periodic tapes, not general windows.

Set z=Tx, y=Tz and w=Ty. Every row has range ≤q+1<2q. Since Tw=q everywhere, w alternates between b and b+q with b∈{0,1}. If b=1, two cyclic edges of y have length q+1. They are opposite edges, force every y-site to an endpoint, and leave no way for the other edges to have length one. Thus b=0, and the alternating zero and q edges of y give y=(c,c,c+q,c+q), up to shift/reversal, with c∈{0,1}.

If c=1, the two consecutive q+1 edges of z go between endpoints and back. Its other edges of length one then give, after translation and rotation, one of the patterns (0,q+1,0,1), (q+1,0,q+1,q). Neither list of edge lengths can close a cyclic x: the first has one length greater than the sum of all the rest, while in the second the two q+1 lengths either cancel or have an imbalance 2(q+1), neither of which can be offset by q. Hence c=0. The two consecutive zero edges of z now force three equal entries and a fourth at distance q. To close an x with such edge lengths, the three equal entries must have the smaller value (three signs on a larger length leave an imbalance bigger than the remaining length). Write them u,u,u and the last u+q. Then u∈{0,1}; the necessary inequality u+q≤3u forces u=1 and q=2. All three unit edges have the same sign, opposite the length-three edge. Conversely (0,1,2,3) folds to (1,1,1,3), (0,0,2,2), (0,2,0,2), and the constant 2.

## Prime-wheel interpretation and eight-periodic continuation

Add a positive a to each entry of (0,1,2,3). For a≡0 mod 3 the four ordinary within-period offsets use only two mod-3 residues and the period drift is zero mod 3. For any odd p>3, setting 4a+6=0 mod p leaves at most four residues per period, hence never fills that wheel. CRT up through the number of sites makes every finite truncation fully admissible. By the interloper-guard argument in the previous note, Dickson would realize all these truncations on consecutive primes. Unconditionally, an exact scan up to ten million found a longest ramp subsequence of seven gaps starting at 73547, with half-gaps (3,4,5,6,3,4,5) and three consecutive 2s at depth four; tied longest windows are not excluded.

The phenomenon is not restricted to depths three and four. The following zero-based eight-periodic words of range 3 have cyclic T^d=2 constantly. The a columns give the unique translations that kill period drift mod 3, 5 and 7, respectively. At each of the listed primes the partial sums of twice the translated word omit a residue; p>8 is automatic after imposing zero drift. Again this is exact wheel survival at arbitrary length, not unconditionally arbitrary prime runs.

| d | word | a mod 3,5,7 |
|---|---|---|
| 6 | 0,0,3,1,2,0,3,3 | 0,1,2 |
| 7 | 0,1,0,3,2,1,2,3 | 0,1,2 |
| 8 | 0,1,2,1,2,1,2,3 | 0,1,2 |
| 9 | 0,0,0,1,0,2,0,3 | 0,3,1 |

There are also actual nonperiodic cap-plus-one examples: consecutive primes starting at 819409 give half-gaps (5,6,3,3,3,4,3,5) and depth-six output (2,2). This does not identify which periodic template, if any, continues at those primes.
