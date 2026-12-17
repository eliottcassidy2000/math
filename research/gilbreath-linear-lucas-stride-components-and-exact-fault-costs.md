# A real-line Lucas bank splits by the lowest active bit

The [line four-slot minima](https://github.com/eliottcassidy2000/math/blob/282e2461588a186fe4f64b5436cb96c04a35282a/research/gilbreath-full-jet-simultaneous-lucas-blindness-and-sharp-linear-padding.md) handle d=a+1 on 2a consecutive target sites. The same exact linear fault costs extend to **every two-bit depth d=a+b**, for distinct powers of two b<a, on the natural target of 2a consecutive sites. More generally the trailing zero bits split *any* Lucas observer into independent physical channels. The decomposition is in the indexed support model; the full-jet lower bound uses the linked simultaneous sparse chamber for depths with at least two set bits.

Let b=2^v be the lowest set bit of d, and let d'=d/b. On a dyadic target length N divisible by b, the visible offsets are bS' with S' the Lucas support of d'. A start t reports only target sites congruent to t mod b. In each residue z, map index z+bj to j; the component is an ordinary indexed depth-d' problem on N/b sites. For unequal pads or forbidden starts, keep the physical allowed starts separately for each component under that map. If both pads are multiples of b, all components have identical normalized pads. Higher signed weights supply no extra worst-case support on the common sparse construction; applying the linear projection to each residue occurrence therefore gives real full-jet counterexamples when required.

## Exact aggregation

For a fixed bank with e arbitrary faulty whole reports and f flagged erasures, each site must have r=2e+f+1 distinct reads. In the formal full-jet model the necessity follows by perturbing just that site inside the simultaneous strict chamber; in the indexed model it follows immediately. Consequently the total minimum is the **sum** of the component r-cover minima. The fault allowance is global, but a worst-case adversary can put every fault where any one site is undercovered. Conversely r-cover in every component suffices simultaneously.

For one wrong whole report and no erasures, assume each site has at least three available starts. Let D_z be the minimum number of distinct starts giving a double cover in component z. The exact global adaptive budget is
```
1 + Σ_z D_z.
```
Read a minimum double cover in each residue. In any ambiguous transcript, choose a site on which feasible tapes disagree; its two reports must disagree and it has exactly two (otherwise take the majority). The one bad report is one of those two. Each assignment of the bad report fixes *at most one* entire tape. The one remaining query sits in the disputed component and decides between them; independent components do not each pay for a final audit. For necessity, on a clean reference tape every site must be double-covered before the algorithm can stop, otherwise changing one site and spending the sole error at its only report preserves the transcript. If it stopped within the double-cover minimum, the last query newly double-covers a site. Change that site inside the strict chamber and switch just the last answer to the changed version. The earlier query choices stay fixed, and the two hypotheses now explain precisely one fault each. This prevents stopping at that budget.

## All two-bit depths

With d=a+b on 2a sites, put A=a/b (a power of two at least two). There are b components, each the depth A+1 line on 2A targets from the linked proof. Multiplying the fixed costs and rescaling the sharp guards gives:
```
       r         min fixed bank          min symmetric pad
       1               a/2                        0
       2               a+b                        b
       3              2a+b                        a
       4              3a+b                       a+b
```
The numbers already hold at the displayed pads; extra padding does not lower them. For one wrong whole report the exact adaptive minimum is **a+b+1**, at pad a. The lower bound on the pad follows already from the endpoint incidence counts: the first r selected offsets are taken from 0,b,a,a+b. The cyclic one-error fixed budget is 3a/2. Thus actual shores cost a/2+b additional fixed queries, and the extra charge depends on the lower active bit, even at a common carrier size.

Examples. Depth 17 on 32 sites (a=16,b=1): 33 fixed and 18 adaptive, recovering the published first family. Depth 24 on 32 sites (a=16,b=8): 40 fixed and 25 adaptive, with sixteen guard sites per side. No residue independence of prime gaps or conclusion about the fixed prime-2 wall is assumed.
