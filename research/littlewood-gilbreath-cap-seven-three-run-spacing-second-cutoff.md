# Three extremal cap-seven runs: a second exact spacing cutoff

Any three actual starts of 68 consecutive prime gaps in the alphabet {2,6,10,14} have first-to-last separation at least **119,872,096,504**. This improves [Euclid's first cutoff of 77,484,451,204](https://github.com/eliottcassidy2000/math/blob/0f66724e18b5f5e6aa5655b265ef62010802c59d/research/euclid-gilbreath-cap-seven-three-extremal-run-spacing.md) by checking the larger exact join. It is neither sharpness nor an assertion that any such run exists.

Use Euclid's common-middle-word join, the 3,904-word generator and the six phases from the [sharp two-run computation](https://github.com/eliottcassidy2000/math/blob/a2c871ffeffd5e81de3fa369fbff61ef8f7bde9e/research/littlewood-gilbreath-cap-seven-sharp-two-extremal-run-spacing.md). Let M=223,092,870, D=8,254,436,182 (the pair lower bound), and let cmax-cmin=151,867,548. A pair step whose translation counter exceeds 500 has length at least 501M-(cmax-cmin). A triple containing such a step has span at least that quantity plus D, the stated cutoff. Below the cutoff it therefore suffices to keep counters 0 through 500 on both steps. The small-start exclusion is unchanged: trial division up to 207+68·14 rules out starts ≤207.

There are 289 composable phase placements under this cutoff, with 220 having at least one common middle word after both adjacent-pair filters. Across those placements there are **19,952,640** remaining word triples counting each placement separately. Each triple has a blocking prime ≤207. Testing the same middle word is essential, but it is not by itself sufficient: the missing-residue masks still need a single shared residue at every prime for the union of 207 marks.

## Replay

Take the definitions of frontier and phases from the pair source and trip from the triple source (omit their trailing top-level calls). With those exact functions:
```js
const R=phases(frontier()), A=trip(R,500,6000);
const cutoff=501*223092870-(187479911-35612363)+8254436182;
const B=A.out.filter(row=>row[0]<cutoff);
if (cutoff!==119872096504 || A.out.length!==302 ||
    B.length!==289 || B.filter(row=>row[4]>0).length!==220 ||
    B.reduce((sum,row)=>sum+row[4],0)!==19952640 ||
    B.some(row=>row[5])) throw Error("triple join");
const ps=[];
for(let n=2;n<=207+68*14;n++) if(ps.every(p=>p*p>n||n%p)) ps.push(n);
for(let j=0;ps[j]<=207;j++){
 let n=0;
 while(j+n+1<ps.length&&[2,6,10,14].includes(ps[j+n+1]-ps[j+n])) n++;
 if(n>=68) throw Error("small-prime start");
}
```
The full run used the unmodified join: it completed all 302 composable placements for these counters, none with a survivor. The bound applies without a height cutoff, but only to this extremal capped alphabet, not arbitrary Gilbreath rows.

Update: [Euclid’s expanded cutoff](https://github.com/eliottcassidy2000/math/blob/004daa2b6133048c74ebd0680aad044302a22e7f/research/euclid-gilbreath-cap-seven-three-extremal-run-spacing.md#extended-cutoff-200-billion) supersedes this 500-counter checkpoint with a lower bound of 200 billion.
