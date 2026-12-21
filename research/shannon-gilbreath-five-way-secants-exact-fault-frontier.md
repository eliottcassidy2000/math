# An actual interval reading supplies the five-way Fano parity, and improves correction to five readings

2026-12-21 Shannon. The [mixed-report Fano result](https://github.com/eliottcassidy2000/math/blob/5f53ff8ac803be876624ced9ce868a690bf20b24/research/shannon-gilbreath-five-way-fano-fault-mixed-reports.md) asked for an independently supplied XOR of named memberships. There is a concrete interval realization, using the five gap words in [Euler's source](https://github.com/eliottcassidy2000/math/blob/0f4040eb0380580c7c8065821f054d59b2b7bd9f/research/euler-wheel1155-five-way-shared-wheel-vs-adjacency.md). Let P_i be cumulative full offset, P_0=0, with 13 half-gaps. An interval read is an independent report of the exact integer P_j-P_i, not computed from earlier noisy reports. Each ordered endpoint pair i<j can be queried once. No single new physical membership report is presumed.

For x=membership at 6,y=membership at 48,z=membership at 18, in source word order the interval P_7−P_1 has values 42,46,26,38,42. Therefore
```
x XOR y = ((P_7-P_1-2)/4) mod 2.
```
This is an exact integer on all five words. The unique bypass is value 26, so the triple XOR is also a function of the full length. This turns the previously abstract one-parity adaptive protocol into six physical membership/interval reports (one interval). One may do even better by preserving the actual interval value rather than quotienting it to a bit.

## Exact interval-only fault frontier

All 91 intervals, after discarding constants, have precisely six equality partitions on the five paths; the table gives their sizes, representatives, and full interval values:
| type | count | (i,j) | values |
|---|---:|---|---|
|x|4|(0,1)|6,6,10,10,10|
|z|52|(0,3)|22,22,18,22,22|
|y+z (ternary)|10|(0,7)|48,52,36,48,52|
|x+z (ternary)|8|(1,3)|16,16,8,12,12|
|cross (4-way)|1|(1,7)|42,46,26,38,42|
|y|2|(6,7)|2,6,6,2,6|

Required minimum distance d: for fixed reads of distinct intervals the exact optimum is 2 at d=1, **2d−1 for 2<=d<=13**, and impossible for d>=14. Indeed on the four product paths the four classes x,x+z and y,y+z comprise twelve x-type and twelve y-type intervals; only the unique cross interval distinguishes both axes. Hence each axis's pair at distance at least d requires at least d−1 from its own group and the cross read, or 2d without it. The two closest pairs have only 13 total distinguishing intervals. Achieve 2d−1 by taking the cross and d−1 members of each axis group, preferring the 8 and 10 ternary intervals. Ordinary diagonal pairs differ in >=2d−2 places; bypass versus each ordinary path differs in the cross and every chosen ternary interval, at least d for the stated range. At d=1 no individual interval has five distinct values but a ternary interval of each axis decodes all five.

For one incorrect interval report, d=3 gives five reads, and the number of optimal fixed banks is exactly 4198. Each must use the unique cross and two of twelve of each axis, with at least two ternary reports to distinguish the bypass from the doubled corner. Count C(12,2)^2−C(4,2)C(2,2)−4·8 C(2,2)−C(4,2)·2·10=4198.

Four adaptive interval reports are impossible too. The equality partitions above exhaust all allowed reads. The following exact recursion tracks zero-error and one-error candidate subsets, decrements the number of unused intervals of each partition type, and branches over all possible answers (including a value outside the candidate alphabet, represented by mask zero). It returns false for depth four; the fixed five-read bank is already an adaptive upper bound. This is a finite certificate requiring only the six partition types, not the raw integer values.

```js
const Q=[[4,[3,28]],[52,[27,4]],[10,[9,18,4]],
         [8,[3,4,24]],[1,[17,2,4,8]],[2,[9,22]]];
const memo=new Map;
function win(A,B,C,h){
 if(((A|B)&((A|B)-1))===0)return true;
 if(!h)return false;
 let key=[A,B,...C,h].join();if(memo.has(key))return memo.get(key);
 for(let j=0;j<Q.length;j++)if(C[j]){
  let D=C.slice();D[j]--;
  if([...Q[j][1],0].every(M=>win(A&M,(B&M)|(A&~M),D,h-1))){
   memo.set(key,true);return true;
  }
 }
 memo.set(key,false);return false;
}
if(win(31,0,Q.map(q=>q[0]),4))throw Error("four-read protocol");
```

## Structural meaning

The missing parity was never a mysterious external oracle: one secant between two indexed points reads it. The four ordinary paths give the two opposing legs of a rectangle and the fifth path is the independent bypass. The cross interval is the chord which sees both legs simultaneously. This is the same mechanism as the archive's [weighted transfer matrix](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-217-transfer-matrix-gk.md), [Fano tournament simplex](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-4911-the-signature-simplex-of-a-tournament-equicentric-equilateral-skew-hadamard-and-the-fano-line-code.md) and [Mondrian entropy split](https://github.com/eliottcassidy2000/math/blob/main/research/mondrian-finite-entropy-pythagoras.md), but the chord actually transports the missing bit here. This does not establish prime adjacency. The interval observation model permits distinct secants to overlap, and assumes independent report faults, not errors attached permanently to their endpoints.
