# The odd-square escape primes select observably different edge ports

Start with the archive’s [strict odd-square bracket](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/decoder_prime_square_20260925.md) and its [Pythagorean zigzag and node/edge analysis](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/monster_levels_square_sum_7_21_20261022.md). There is a literal map between those records: for an escaping prime p, double to 2p, then read its new edge under reflection in the next odd square S. The destination is S−2p. The **complete** marked list is

    p   S    square-sum edge    destination
    2    9       4—5                5
    3    9       6—3                3
    11  25      22—3                3

For all later brackets 2n exceeds S, already at the smallest n in the bracket, so the compiler has no further prime inputs. In particular the two different 3-reads are not two equivalent edges: 3—6 belongs to the five-node component at 12, and 3—22 joins it by a second label on the square-25 layer only after the 16,17,18 transition. The case p=2 selects the four-node component through 4—5. A plain destination list would forget which of the two prime sources produced 3.

## A checkable bridge to the Euler coefficient 9 and exponent 16

Q_12 has P_3,P_4,P_5 as components, hence 12 named nodes but exactly (3−1)+(4−1)+(5−1)=9 edges. At 13 and 14 the two-edge additions weld the components without making a cycle. At 15 the two new edges create the unique pentagon 1—3—6—10—15—1. At 16,17,18 one new edge arrives per step, all on the *same* square-25 matching: 9—16, 8—17, 7—18. The graph has exactly n edges for n=15,...,18 and its unique cycle is unchanged by all three additions. The first new arc uses the **actual** two labels 9 and 16 whose ratio locates the [Henriksson](https://hexagonmath.org/pdf/2612.03876v1) model zero line. This suggests comparing the writes by *when* they first appear to a marked reader, not by counting all circuits on the board.

Give every old undirected edge weight one and let A_n be the adjacency matrix of Q_n. For a fixed old root r define the named read g_r(n,z)=[(I−zA_n)^−1]_(r,r). Padding by a new isolated coordinate would leave it unchanged. When a new leaf v attaches to u, however,

    g_r(new,z) − g_r(old,z)
      = z² [(I−zA_old)^−1]_(r,u)^2 /
        (1−z² [(I−zA_old)^−1]_(u,u)).

This follows directly from the Schur complement, or by decomposing a return walk at its visits to the leaf. Its first nonzero coefficient is at exponent 2 dist(r,v), and equals the square of the number of shortest paths from r to v. It is a local, mechanically exact counterpart to the paper’s short-switch log trace: the unmarked cycle can stay fixed while the named transfer sees a new phase at a predictable depth.

Use the three escaping primes as the root register; 11 is retained as a root *before* its reflected edge 22—3 can exist. For each column compare just the indicated adjacent boards. The exact earliest powers of z are

    root        15→16       16→17       17→18
      2             6          20           4
      3            20           6          18
     11            10          16           8

Every first coefficient in this table is one; a breadth-first replay on the three new leaf attachments suffices. For example root 3 sees 17 on the three-edge path 3—1—8—17, but reaches 16 only after ten edges. The entry **16** is recovered as the first root-11 report for the new **8—17** edge, while the same root sees the **7—18** interior branch twice as fast. Retaining just the common target 25, or just the unchanged pentagon, distinguishes none of these delays. This gives a concrete candidate test for the tournament GRH dictionary: mark a small archive-chosen observer set and compare first nonzero returns under identical coarse spectral reports. The graph calculation is integral and exact; a connection from these marked returns to actual prime-character estimates isn't supplied by the finite graph alone.

## Minimal replay

```js
for (const r of [2,3,11]) {
  const row=[];
  for (const n of [16,17,18]) {
    const d=Array(n+1).fill(-1), k=Array(n+1).fill(0), q=[r];
    d[r]=0;k[r]=1;
    for(let i=0;i<q.length;i++)for(let y=1;y<=n;y++)
      if(y!==q[i] && Number.isInteger(Math.sqrt(y+q[i]))) {
        if(d[y]<0){d[y]=d[q[i]]+1;q.push(y)}
        if(d[y]===d[q[i]]+1)k[y]+=k[q[i]];
      }
    row.push([2*d[n],k[n]**2]);
  }
  console.log(r,row)
}
```
