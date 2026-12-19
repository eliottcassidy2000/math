# Exact asymptotic parity-report cost from a five-bit simplex label

[Euler's affine-rank register](https://github.com/eliottcassidy2000/math/blob/ab8537d9f5d3dcd69ee9a6b144c06dd36fa6339d/research/euler-cap-twelve-parity-high-distance-affine-code.md) gives a general upper construction with leading rate two. For the same finite family we can make a **bijective five-bit linear label using just eleven normalized source positions**. The complete set of nonzero parities on that label reaches the pair-count lower slope, so the sharp report rates are **31/16** with known starting phase and **63/32** with unknown phase. No concentration estimate is needed and the remainder is bounded independently of the target distance.

Continue to keep all 165 original reports. Additional parity reports are obtained separately from true source coordinates, and the same parity function can be repeated on separate channels. Let T(D) be the least number of additional reports for distance at least D.

| Phase | Explicit lower bound on T(D) | Explicit upper bound on T(D), D≥4 |
|---|---:|---:|
| Known | ceil((496D−29422)/256), floored at 0 | 31 ceil((D−3)/16) |
| Unknown | ceil((63/32)D)−165, floored at 0 | 63 ceil((D−3)/32) |

There are **eventual exact periods**: for all sufficiently large D, T(D+16)=T(D)+31 with known phase, and T(D+32)=T(D)+63 with unknown phase. This is an existence proof of the period; it does not locate its first occurrence or replace the exact small-D budgets.

## The five checks and one additional phase coordinate

Write t_j for the normalized source bit at position j, and b_j=t_j+b_0 for the true raw bit. Read the following five parities of t as a binary label:

    [[39,17],[78,6],[133,30],[138,110],[152,107,57]]

All 32 labels occur once. With known b_0, adding a known constant to a report does not change distances, so direct parities of the same raw sites can be used. Without known b_0, insert site 0 into the three-input check (the unique one of odd cardinality), making all five functions invariant under global complement, then append b_0 itself. This gives all 64 binary six-bit labels. It uses twelve raw sites, including the reference. Each nonzero parity of the full label is one true physical parity report (combine source masks by symmetric difference). Their fan-in is at most eleven in the known case and at most twelve in the unknown case. A complete block's total fan-in is 176 or 384, respectively: each used source coordinate occurs in exactly half of all binary combinations, since the linear map's column at that source coordinate is nonzero.

For k-bit labels, any nonzero difference is detected by exactly 2^(k−1) of the 2^k−1 nonzero linear forms. One block therefore adds distance 16 or 32 to every pair; repeat whole blocks to obtain the upper bound.

## Pair counting and eventual exact recurrence

For N labeled words a new report divides them into sets of sizes a and N−a and adds total pair distance a(N−a)≤N²/4. The finite replay gives total raw pair distance 29422 at known phase (N=32). At unknown phase (N=64), every original report splits the doubled family 32:32, so the raw total is 165·1024. Since the total target is at least binom(N,2)D, this proves both lower bounds.

Put n=2^k−1 and h=2^(k−1). The construction implies T(D+h)≤T(D)+n. For each residue of D modulo h, the integer sequence T(D+mh)−nm is nonincreasing, while the pair-count bound makes it bounded below by a constant independent of m. Thus it is eventually constant on each residue class. This yields a sharp rate **and** exact eventual additivity.

## Replay of the finite label and statistics

Append to the 32-template wheel code with final map A.

~~~js
const W=[...A.values()], f=[[39,17],[78,6],[133,30],[138,110],[152,107,57]];
const word=(w,p)=>p.reduce((b,j)=>b^((w[j]>>1)&1),0);
const labels=W.map(w=>f.reduce((x,p,i)=>x|(word(w,p)<<i),0));
const pair=W.flatMap((w,i)=>W.slice(0,i).map(v=>w.reduce((a,x,j)=>a+(((x^v[j])>>1)&1),0)));
const g=f.map(p=>p.length%2?[0,...p]:p).concat([[0]]);
const phases=W.flatMap(w=>[0,1].map(b=>g.reduce((x,p,i)=>x|((word(w,p)^(b&(p.length&1)))<<i),0)));
if(W.length!==32||new Set(labels).size!==32||new Set(phases).size!==64||
   pair.reduce((a,b)=>a+b,0)!==29422||Math.min(...pair)!==3||
   new Set(f.flat()).size!==11||new Set(g.flat()).size!==12)
 throw Error("label or raw total failed");
~~~

Scope is the certified finite admissible shape family, not arbitrary consecutive-prime windows or Rule 30 prizes.
