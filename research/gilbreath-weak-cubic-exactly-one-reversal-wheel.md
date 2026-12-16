# Exactly one genuine reversal: parametrization and sharp wheel span

[Fermat’s census](https://github.com/eliottcassidy2000/math/blob/b92016c9200f798ceced0f7c8e2beb813d253ecb/research/fermat-gilbreath-three-sign-cubic-weak-prime-realizations.md) found zero and two genuine minority reversals, but no one-reversal window through 10^9. Exactly one genuine reversal is nevertheless possible on an admissible prime wheel. Its unique smallest span is 220, up to reflection.

Orient the weak tape so that its first three difference rows have nonnegative signs and divide the even prime gaps by 2. Let u be the third row (five entries), v the four magnitudes of its successive differences. The next three signed rows impose v nondecreasing, opposite weak signs on the two second differences of v, and the first of their magnitudes no greater than the second.

If the fourth-row assignment is (+,−,−,+), with no genuine minus then v0=v1=v2=0 and no subsequent minus is possible. With exactly one genuine fourth-row minus one has v0=v1=0 and v2>0. To avoid any further genuine minus, the sixth row would then have to be (v2,0), which fails the last comparison. If the fourth-row assignment is (−,+,+,−), a nonzero first magnitude forces a nonzero last magnitude, so it must be the last slot that gives the single genuine reversal. Thus v=(0,a,b,d) with d>0. The sixth row is (b−2a,d−2b+a); it has no genuine minus, so its first entry must be zero (a zero at its second position would force both zero). Consequently b=2a and d≥3a. The complete parametrization is

    u=(t,t,t+a,t+3a,t−c),   t,a≥0, 0≤c≤t, 3a+c>0,

where d=3a+c. This conversely gives exactly the single genuine fourth-row reversal on the last slot.

With initial half-gap g≥1 and d1,e1≥0 the starts of rows one and two, the half-span is 8g+28d1+56e1+70t+22a−c. Enumerating this linear budget through 110 gives 59 tapes, of which 50 cover all residues modulo 3, eight more do so modulo 5, and one passes both plus modulo 7. No larger prime can be covered by nine endpoints; parity is automatic. The unique increasing tape is

    (4,6,8,10,12,20,52,108),
    offsets = (0,4,10,18,28,40,60,112,220).

It misses classes modulo 3, 5 and 7, but is not a consecutive-prime witness. As in the [strict composite-cover construction](https://github.com/eliottcassidy2000/math/blob/6334b5dc0da6dc773412ef78be43d0182f9de8c6/research/gilbreath-three-sign-cubic-prime-wheel-full-cover.md), a separate fresh prime >220 for every undesignated offset forces those positions composite on a CRT progression and leaves nine admissible endpoint forms. Dickson's conjecture would give a consecutive one-reversal window; the finite absence is not a local residue obstruction. Compare the [strict all-block gap fence](https://github.com/eliottcassidy2000/math/blob/180d45a0466ee2650db545c38437bdbc67ae6fda/research/gilbreath-three-sign-aligned-block-sharp-cubic-fence.md) for what changes when ties are forbidden.
