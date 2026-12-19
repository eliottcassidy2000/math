# Third-band palindrome pruning and its first plateau

Extend the [second pruning band](https://github.com/eliottcassidy2000/math/blob/6516c21b32b66258f4aa154f3b236b5f97c0f5aa/research/chord-palindrome-balanced-second-band-optimal-pruning.md). For m≥6, put q=2^(m−2). After its last budget e=2m−4, append these optimal minimum gaps, one per successive deletion:
```
21q−6·2^j−2   (j=m−4 down to 1);
21q−14         (one additional copy of the j=1 entry);
21q−10.
```
Thus e=3m−8 and e=3m−7 tie at 21q−14, and e=3m−6 gives 21q−10. The collars preserve the result.

The next unit band has stripped prefix z=3q+w: the top set bits have values 2q and q, and w<q/2 has m−4 ones. Thus w=q/2−1−2^j for j=0,…,m−4. The unit cost 6z+2+2(z mod 2) gives the third band, with the final parity correction at j=0. The earlier band ends at z=3q−2 and this lists every admissible z in [3q,3q+q/2). Every unit pair is disjoint from every other unit pair.

Through 21q−10 the only nonunit adjacent gap is still 15q−12. For a=3 in the established even-address pivot bound, the prefix B≥q/2−1 gives cost at least 24q−48>21q−10 when q≥16. For a≥4 the earlier bound ≥24q suffices. For a=2,b≥1 the bound is ≥24(q−1), and for a=1,b≥1 the earlier bounds are ≥min(30q−18,48q−34), all above the band. For a=2,b=0 the second-smallest stripped prefix z≥3q/4−1 gives cost ≥(45/2)q−14>21q−10. So the only component of consecutive small adjacent edges that is not a single unit pair is the known joint nonunit/unit seam. Its three vertices have adjacent distances 15q−12 and 6q−2 and outer distance **21q−14**.

For a target at most 21q−14 the same shared-endpoint deletion works and each disjoint unit pair shorter than target forces one deletion. This proves the new band entries through j=1. Above 21q−14 the exceptional three sites are pairwise in conflict, so they need two deletions instead of one. Every other small unit pair is disjoint from them: the nonunit edge's nonshared endpoint ends in 11. Thus at budget 3m−7 the extra deletion is unavailable, forcing the repeat. At budget 3m−6 delete two sites of the triple and hit the other low unit edges. A newly joined gap either contains an above-threshold edge or would require two retained sites within the exceptional component, which is impossible. This attains 21q−10; beating it must also hit its disjoint unit pair, proving sharpness.

It is a pruning theorem for this code, not general Chan–Pak coverage.
