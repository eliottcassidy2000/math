# Frankl 161: saturation of the x-bearing rows excludes the last four-active path

December 12, 2026. **Conditional exclusion.** In the stabilized no-triple antichain branch with a seven-edge tight direction x, exactly three tight points x,y,z, and exactly two split degree-77 projected witnesses u,v, the exterior rank-four witness graph cannot be the four-vertex path. This closes the both-clean boundary of the [previous four-active path gate](frankl161_path4_tagged_lifts_excluded_erdos_20261212.md). It does not exclude the other surviving graphs or improve [Long's proposed universal lower bound](https://github.com/long-mathematics/frankl-union-closed-sets/blob/244d20f886663d1b97aa9b6efa704b4b1afaa2cd/research/finite161/README.md).

## What equality leaves in H

Use H for the projected x-bearing rows, L for the x-omitting rows and P_x=H∩L for the seven complete edge bases. Thus |H|=80, |L|=81. The family H is an upper ideal of H∪L: if it contains a projected subset of an L row, join its x-bearing lift to that L row. Also the union of any H row and any L row stays in H. The [split absorbers](frankl161_split_witness_absorbers_erdos_20261211.md) show that each of the three witness-bearing members of P_x contains **both** y and z.

The prior gate leaves only n=15 and clean tight basis families, with y supported on a single empty inactive bank and z supported on full and empty inactive banks. Call the four active path vertices T and the inactive exterior I. Every y-basis is witness-free, omits z and x, has empty inactive trace, and contains at least three active vertices. All four active co-singletons occur among these bases; see the rank and empty-intersection argument in that gate.

The prior lower charge is exactly 80 here: 15 shell rows, four witness-free edge lifts, 18 witness-bearing 00 packets, and 43 new singleton/double packets. These contributions are disjoint **physical** rows. In the 00 packets the inactive trace is empty. In the y-only packets it is likewise empty, and there are exactly 15 such new rows. The other 28 new singleton/double packets bear z. The shell contributes 14 rows bearing z, giving
```text
|{A∈H:z∈A}| ≥ 14+28=42.
```
Most importantly, there is no room for uncharged H rows. Since z has degree 80 in the original family, at most 38 rows of L can contain z.

## Push the saturation into the x-omitting family

For R∈L with trace 00, adjoin a witness-bearing 00 packet. The union has trace 00 and keeps the inactive part of R. A witness-bearing trace-00 row cannot be a shell row (it omits both tight marks), nor one of the witness-free edge lifts. It therefore belongs to the 18 charged 00 packets and has empty inactive trace. Hence R itself has empty inactive trace.

Such a 00 row carrying a witness cannot contain an active edge: a forced facet consisting of that edge and that witness lies in H, so the upper-ideal rule would put R in P_x, where every witness-bearing row contains y and z. An independent active mask in the path has at most two points. By minimum nonempty rank four, a witness-bearing 00 row must therefore have **both** witnesses and exactly two independent active points. There cannot be two different such rows, since their union would contain at least three active points and therefore an edge. A witness-free 00 row is either empty or the full active four-set. The latter cannot coexist with any witness-bearing 00 row, again since their union would contain a witness and an active edge. Therefore
```text
|L_00| ≤ 2.
```

Now take a row R∈L having y but not z. Some y-basis lies in R, by irreducible generation, so R contains at least three active vertices, and hence an active edge. It cannot carry a witness, by the same upper-ideal rule. Adjoin it to a y-only packet with **just one** witness. The union stays y-only and still has exactly one witness. It cannot be a shell row because it omits z and the other witness. It must therefore be one of the counted y-only packets, with empty inactive trace. Consequently R uses only y and at least three points of T, giving
```text
|L_10| ≤ binom(4,3)+binom(4,4)=5.
```

But the three disjoint pieces now give |L|≤38+2+5=45, contradicting |L|=81. This eliminates the last four-active path lift. The transfer to reuse is that a saturated witness-packet layer can forbid an entire inactive trace of the **opposite** lift, not just consume its own row budget. No conclusion on the proposed 161-set floor follows without the other graph and witness branches.
