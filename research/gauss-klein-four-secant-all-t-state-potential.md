# All-fault feedback law for the two Klein-four secant palettes

[Neményi's span-21 secants](https://github.com/eliottcassidy2000/math/blob/05085405a8d78ec9ec7931ff1a6e09a086938a5e/research/nemenyi-gilbreath-klein-four-secants-split-fault-frontier.md) give the four addresses 00,01,10,11 and two report palettes. In this extension **independently faultable repetitions** are allowed, rather than requiring physically distinct intervals. Full integer values are retained.

| Palette | Fixed at required distance d | Adaptive against t wrong reports |
|---|---:|---:|
| x,y and just one of the two chords x−y,x+y | ceil(3d/2) | **3t+2** |
| x,y and both chords | ceil(4d/3) | **2t+2** |

At distance d, a fixed bank tolerates t errors when d≥2t+1. The first adaptive law equals the fixed law at that distance. The second is strictly cheaper adaptively for t≥2.

## State-by-state proof for both chords

Each candidate has an integer remaining allowance (a negative allowance means it is excluded). With at least two live candidates, let S be the sum of the two largest allowances. The exact remaining number of reads is
```
S+1, except at a tie of all four live allowances, when it is S+2.
```
Any selected pair can be kept live for the sum of its allowances by spending at most one per answer. This proves S+1 as a lower bound. At a four-way tie, every available report has a two-element cell. Answer with such a cell to preserve a pair at their full allowances, proving S+2.

For the upper bound, from a four-way tie ask either chord. Every feasible answer takes the position out of the tie without increasing S. In a non-tied state choose a report that separates every pair whose allowances sum to S:
* With a unique largest candidate, choose the chord on which that candidate is a singleton.
* With two tied largest candidates, choose any report separating them.
* With three tied largest candidates, choose the chord injective on that triple (one of the two always is).

Then S drops by at least one if two or more candidates survive. The only possible exception to a one-step drop of the **whole** potential is a transition back to a four-way tie. Immediately before such a transition, the old allowances must be k and k+1, with all k+1 candidates charged and all k candidates uncharged. When at least two candidates have allowance k+1, S itself drops by two, paying for the tie premium. With a unique largest candidate such a transition cannot occur: the three lower candidates would have to give the same answer, whereas the chosen chord has cells of size at most two. This proves the exact potential including arbitrary nonuniform states. An out-of-alphabet reply charges everyone and cannot make the state harder.

## One chord, and the fixed laws

The doubled pair of the only available chord, together with either other corner, gives a triple on which every available report is binary. Starting with t allowances each, answer by the majority of the three candidates while all survive; every answer costs at most one allowance. At the first elimination, the remaining pair's allowances total at least 3t+1 minus the number of reads already spent. Keeping both alive as above forces at least 3t+2 in total. A fixed bank at d=2t+1 attains this.

For one chord, if the multiplicities are a,b,c for x,y,chord, the binding constraints are a+c,b+c,a+b≥d. Sum them for the lower bound; use a=b=ceil(d/2) and c=floor(d/2) to attain. For both chords use multiplicities a,b,c,e; the four binding constraints are a+c+e,b+c+e,a+b+c,a+b+e≥d. Summing yields 3(a+b+c+e)≥4d. Take q copies of each when d=3q. For d=3q+1 add one copy of each axis; for d=3q+2 add one of each axis and one chord.

Thus the extra integer chord does more than distinguish an additional pair in a fixed bank: it gives a report separating any three-way tie, which stops the slow majority branch. This is a theorem about the specified wheel readout, not about common prime realization.
