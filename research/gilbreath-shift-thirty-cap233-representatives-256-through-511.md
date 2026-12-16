# Cap-233 twelve-mark endpoint screen, representatives 256–511

Continue the [independent cap-233 progression replay](https://github.com/eliottcassidy2000/math/blob/f1f94d79fcf363c063b030346b38fd482d894f0e/research/gilbreath-shift-thirty-cap233-next-192-representatives-endpoint-screen.md) on all 49,344 sharp joint classes. The new range 256 ≤ i < 512 has **12,632,064 distinct physical starts** whose interiors are composite by the original wheel. Of the **255,153** starts surviving the endpoint sieve through 2003, all have a composite among the first six marked endpoints. A single start passed five strong base-two tests, then failed the sixth. Strong base-two success is not a proof of primality. This excludes only the stated start range in this row.

| Index range | All survive sieve | First one passes base 2 | First two | First three | First four | First five | First six |
|---|---:|---:|---:|---:|---:|---:|---:|
| 256–319 | 63624 | 3950 | 252 | 22 | 4 | 0 | 0 |
| 320–383 | 63571 | 3884 | 259 | 8 | 0 | 0 | 0 |
| 384–447 | 63813 | 3928 | 245 | 25 | 2 | 1 | 0 |
| 448–511 | 64145 | 4032 | 234 | 18 | 0 | 0 | 0 |

**Replay:** In the linked note's Python loop replace `(0,64,128,192)` with `(256,320,384,448)`, producing the exact rows `[[63624,3950,252,22,4,0,0,0,0,0,0,0,0],[63571,3884,259,8,0,0,0,0,0,0,0,0,0],[63813,3928,245,25,2,1,0,0,0,0,0,0,0],[64145,4032,234,18,0,0,0,0,0,0,0,0,0]]`.