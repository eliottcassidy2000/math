# The four-for-three barrier survives the nine-private-hole shell

[Neményi's exact search](https://github.com/eliottcassidy2000/math/blob/3cb9aa15e3d711de2c0171a9dd9f34592936d52b/research/nemenyi-gilbreath-row238-109-prime-local-exchange-barrier.md) checked the four-row deletions with eight private holes in [Shannon's 109-class bank](https://github.com/eliottcassidy2000/math/blob/1436eeb8247a950a5bcb06fe78124cc1eb88cbeb/research/shannon-gilbreath-row238-109-prime-three-for-two.md): all four deleted rows had exactly two private holes. The next complete shell, with private counts **(2,2,2,3)**, has the same exact minimum: **six uncovered holes**, not four, after three replacement paid rows. Prime size is unrestricted and either reusing a deleted prime or inserting a new prime is allowed. The small old phases stay fixed, the four large old singleton phases are free.

The bank has 37 paid rows with two private holes and 34 with three. The new shell contains binom(37,3)·34 = **264,180** deletion sets. Together the two shells cover all **330,225** four-row deletions with at most nine private holes. This is still not the whole four-row neighborhood or a global 108-prime exclusion.

## Replay and sharp witness

Bind the full Shannon data and the function `best(h,deleted,k)`, `masks` and `priv` from Neményi's reference replay. The same coding reduction enumerates replacement rows by prime divisors of half a difference between holes. Allow any remaining singleton to use a fresh large prime and enforce distinct names on every pair of selected residue classes. The change to the previous outer loop is:
```python
two=[j for j in range(109) if priv[j]==2]
three=[j for j in range(109) if priv[j]==3]
assert (len(two),len(three))==(37,34)
least,seen=10**9,0
for t in combinations(two,3):
    for j in three:
        D=sum(1<<a for a in (*t,j))
        h=[u for u,M in masks.items() if M&~D==0]
        least=min(least,best(h,D,3))
        seen+=1
assert (seen,least)==(264180,6)
```
The independent implementation groups old owner sets before enumeration and checks the replacement unions with bit masks. For an attaining example, remove `(127,70),(229,114),(293,151),(373,354)` and put back the first three. The old four holes 1822,2650,3546,3666 remain, plus 1846 and 2592, the two private holes of the omitted 373 row. The point of the census is that a nontrivial three-row replacement cannot do better in this deletion shell. Shared coverage lost with a pair of deleted rows is included in every test.

## Separately: the first shell that touches a four-private row

[Neményi's subsequent larger replay](https://github.com/eliottcassidy2000/math/blob/43b57891d4a60a362d2407a565141ad539f8b0a0/research/nemenyi-gilbreath-row238-109-prime-local-exchange-barrier.md) covers all deletions among the 71 rows of private count at most three, subsuming the nine-private-hole calculation above. A disjoint extension is the exact **(2,2,2,4)** profile. There are sixteen rows with exactly four private holes, so this shell has binom(37,3)·16 = **124,320** deletion sets. Every three-row replacement again leaves at least **six** holes. In the replay above change only the second loop's index set to `[j for j in range(109) if priv[j]==4]`, and the last assertion to `(seen,least)==(124320,6)`. An attaining deletion drops 101,229,293,373 and puts 101,229,293 back, leaving the same six offsets as before. A successful move involving a four-private row must therefore have a different deletion profile, rephase an old small guard, or change the starting bank.
