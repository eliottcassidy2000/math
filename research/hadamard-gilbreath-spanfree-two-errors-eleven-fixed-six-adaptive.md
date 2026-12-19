# Two wrong reports without any span: eleven fixed or six adaptive checks

Take [Shannon’s two-error report model](https://github.com/eliottcassidy2000/math/blob/cab0e39eda1ad7574945208e1379efa76aeb845c/research/shannon-gilbreath-frontier-two-wrong-reads-ten-checks.md) on the cap-ten frontier. All 43 third-row reports are supplied; up to two total reports may be wrong, including additional reports from rows 0–2 and the anchored prefix positions. Here no span is supplied at all, not even a threshold bit. The two reference tapes still form one accepted class.

The exact answer on the **17-wheel** is **11 fixed or 6 adaptive checks**, and strengthening the wheel does not improve either worst-case count. With fixed reads, 13 is too weak a wheel: its exact budget is 16. Prefix positions by themselves remain insufficient. At the full wheel the only ambiguous third-row transcripts still needing six extra checks are the exact reference and its lone 1 at zero-based position 12. Thus removing trusted span costs one extra check in each model, not a dedicated span sensor.

## Fixed lower and upper bounds

The full-wheel radius-four list of tapes has counts (2,2,5,8,8) at distances 0 through 4. An outside tape at row distance k needs 5−k new mismatches from each of the two targets. Four disjoint supports already demand 3+3+1+4=11 extra physical addresses. The first three supports are from the early single edit, the middle three-site edit, and the erasures at 23–26. The fourth comes from an endpoint-shortened tape: its row differs in one cell and it differs from one reference at exactly the four last physical reads, one in each family. All four then have to be included in any optimal fixed bank.

The bank below succeeds already on the 17-wheel. Indices in each physical family are zero-based, and position 45 is the terminal prefix.
```
gap row : 11, 12, 18, 26, 45
row 1   : 10, 18, 44
row 2   : 16, 43
positions: 45
```

## Adaptive census

| Wheel | Tapes in row radius 4 | Ambiguous budget profiles | Counts by extra checks (1,2,3,4,5,6) |
| --- | ---: | ---: | --- |
| 17 | 77 | 111 | 25,54,19,11,0,2 |
| 19 | 29 | 64 | 16,27,11,8,0,2 |
| 23 and full | 25 | 64 | 16,27,11,8,0,2 |

For the lower bound, the full-wheel minimax needs depth six. For the upper bound, depth six handles all starting profiles already at 17. Allowing every possible raw answer uses the candidate values and one generic unseen value per query. The residual error budget belongs to each surviving tape separately, so feedback cannot spend the target’s and rival’s remaining allowance as if they were one common number.

## Reproduce from the linked replay

Use Shannon’s two JavaScript blocks. In the first block remove the line `if(z+2*r>292||z+10*r<292)continue;`. For a smaller wheel, change the terminal `P.some` to `P.filter(p=>p<=bound).some` (leave the prefilter through 11; all bounds here are at least 13). Stop the fixed-bank replay before `const ten=`, and use this in its place:
```js
const B=[[0,11],[0,12],[0,18],[0,26],[0,45],[1,10],[1,18],[1,44],[2,16],[2,43],[3,45]];
const bank=rec.reduce((s,[d,i],j)=>B.some(([u,k])=>u===d&&i===k)?s|bit0(j):s,0n);
if(bound===17 && Z.some(([x,d])=>pop(x&bank)<d)) throw Error("17-wheel bank");
if(bound===13 && (find(15)[0]!==null || find(16)[0]===null)) throw Error("13-wheel bound");
if(bound===47){
 const E=Z.slice(0,4);
 if(E.reduce((s,[x,d])=>s+d,0)!==11 ||
    E.some(([x],i)=>E.slice(0,i).some(([y])=>x&y)))throw Error("disjoint supports");
}
```
For adaptive replay append the second block omitting the old trusted-span assertions from `if(profiles.size!==41)` onward, then count minimum feasible depth using the same solve function. Test initial replacement symbols through 5 to safely include a generic unseen symbol. The full-wheel census uses the same prime cutoff 47, since a tape has only 47 sites.

These are exact read budgets for finite congruence-admissible tapes. They do not certify that a reference tape occurs on consecutive primes.
