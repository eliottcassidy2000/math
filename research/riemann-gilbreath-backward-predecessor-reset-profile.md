# The exact predecessor cost of every 34-reset depth-ten seam

Put passing depth-ten starts at 0,6,12 on one physical cap-291 tape. On the last seam require the standalone optimum of 34 resets. Although [all six optimal last-seam patterns admit a predecessor](https://github.com/eliottcassidy2000/math/blob/24bf3ee1dccd11fd14d801898eaeba783aebf376/research/riemann-gilbreath-forward-reset-friction-and-asymptotic-reversal.md), that predecessor must pay at least **38** resets, not merely 35. Each three-prime list names the extra resets beyond the 31 primes forced on every standalone seam. The complete minimum predecessor price is:

| Last-seam extra resets | Minimum first-seam resets | Optimal first-seam extra sets |
|---|---:|---:|
| 347, 433, 677 | 39 | 2 |
| 347, 463, 677 | 40 | 1 |
| 463, 541, 677 | 38 | 2 |
| 347, 541, 677 | 38 | 4 |
| 541, 647, 677 | 38 | 2 |
| 347, 677, 751 | 39 | 2 |

In particular any adjacent pair of seams that includes a cost-34 seam costs at least **72 in total**, and this is sharp. The cheap seam necessarily comes last. This is not a claimed lower bound of 72 when neither seam has cost 34. Retaining the names of the resets, rather than just the last-seam cost, changes the predecessor minimum by two.

## Witnesses and replay

Each line is `last extras / first extras : physical words`. Raw residue occupancy checked each tape against all nontrivial guards on both unions and on its three separate windows.
```
347,433,677 / 347,421,479,503,541,593,677,751: 3,0,0,103,41,99,89,9,51,104,16,69,17,9,86,66,77,84,20,75,15,6
347,433,677 / 347,421,463,541,593,677,691,751: 3,0,0,31,77,99,53,9,84,104,4,105,17,9,14,102,41,84,20,75,15,8
347,463,677 / 347,421,463,487,541,593,677,691,751: 27,0,2,32,87,72,89,3,84,32,15,105,17,9,14,66,77,72,20,39,15,6
463,541,677 / 347,433,467,541,593,677,751: 29,72,2,104,51,99,17,81,12,32,75,99,17,9,86,102,41,72,20,3,15,6
463,541,677 / 347,463,467,541,593,677,751: 3,0,26,32,87,99,17,81,15,32,75,99,17,9,14,102,41,72,20,39,15,6
347,541,677 / 347,421,433,467,541,593,677: 29,72,2,104,51,93,17,39,12,31,77,99,17,9,17,66,77,72,20,51,17,6
347,541,677 / 347,421,463,467,541,593,677: 3,0,26,32,87,75,17,45,15,31,77,99,17,9,17,66,77,72,20,51,17,6
347,541,677 / 347,433,467,541,593,613,677: 29,72,2,104,51,99,17,45,12,31,77,99,17,9,17,66,77,72,20,51,17,6
347,541,677 / 347,463,467,541,593,613,677: 3,0,26,32,87,99,17,45,15,31,77,99,17,9,17,66,77,72,20,51,17,6
541,647,677 / 347,433,467,541,593,677,751: 29,72,2,104,51,99,17,81,12,32,75,99,17,9,86,102,41,72,92,3,15,0
541,647,677 / 347,463,467,541,593,677,751: 3,0,26,32,87,99,17,81,15,32,75,99,17,9,14,102,41,75,92,3,51,0
347,677,751 / 347,421,479,503,541,593,677,751: 3,0,0,103,41,99,89,9,51,104,15,69,17,9,86,102,0,63,20,3,84,32
347,677,751 / 347,421,463,541,593,677,691,751: 3,0,0,31,77,99,53,9,87,104,3,105,17,9,50,102,0,63,20,15,84,32
```

Use the [standalone resetting optimizer](https://github.com/eliottcassidy2000/math/blob/2457aa950e0aadd5e11291e6d593cc4c6379310c/research/riemann-gilbreath-two-depth-ten-windows-exact-phase-reset-budget.md). The fixed constraints are the three shifted depth-ten banks and the depth-16 bank shifted to start 6. In that shifted bank leave out the three always individually forced omissions {431,571,599} and the prescribed last-seam triple. The optional constraints are the depth-16 bank at start 0 except {431,571,599}. No capacity-forced prime appears in either depth-16 bank. Append each box after filling physical coordinates not owned by that bank with full masks. Then use the same empty-core hitting search, now removing only optional start-0 constraints. For the six rows in table order the search visited 615, 95, 11, 18, 11, 602 removal sets. The checked optimum extra counts were 8, 9, 7, 7, 7, 8 and there are no other attaining extra sets; these counts do not count tapes.

This is arithmetic compatibility of one finite tape, not a bound on actual prime runs or a statement about the minimum long-run reset rate.
