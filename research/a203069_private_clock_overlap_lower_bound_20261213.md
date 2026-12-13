# A203069 sparse obstruction: overlaps force at least 22p/217 starts

The [finite automaton](https://github.com/eliottcassidy2000/math/blob/12a04508da15c1edd98f0dc99e522faf81b8eb4c/research/a203069_extremal_obstruction_clock_eventual_periodicity_20261213.md) makes the two asymptotic slopes rational. Here is a lower bound on the smaller one without computing that automaton: every cover of a cyclic clock of length p>42 by translates of S={0,1,3,6,7,10,12,13,15,18,21} needs k≥ceil(22p/217) starts. This improves the elementary ceil(p/11). The period-eight upper slope remains 1/8; the exact smaller slope is not determined.

Order the starts cyclically and let g_i be consecutive positive gaps. Let f(g)=|S∩(S+g)|, zero when g>21, using ordinary integer differences. Put h(a,b)=|{s∈S : s−a−b∈S, s−a∉S}|. For each residue x, the starts whose translates cover x lie in the 21-slot backward arc together with its endpoint. Open the cyclic order outside that arc. Adjacent covering starts count all the edges of the runs of ones in this linear order. Consecutive triples with membership 101 count single-zero separators between runs, and hence no more than the number of runs minus one. An adjacent-pair contribution uses a forward gap ≤21, and a 101 contribution uses two forward gaps totaling ≤21, so neither can cross the external cut. Summing m_x−1 over residues x of multiplicity m_x gives
[
11k-p \ge \sum_i f(g_i)+\sum_i h(g_i,g_{i+1}).
]
In particular the inequality tracks a hole between two comparison reports; separate pair overlaps do not charge it.

For every positive g, g+6f(g)≥16, with equality only at 4 and 16 and slack at least 3 otherwise. This is a 21-entry difference check; for g≥22 it is immediate. Also h(4,4)=3 and h(4,16)=1. Let A count gaps 4 and B count all gaps other than 4 and 16. There are at least max(0,A−B) of the displayed patterns with first gap 4. Multiply the overlap inequality by six and add the sum of the gaps:
[
50k-5p \ge 3B+6\max(0,A-B).
]
The right side is ≥(12A+15B)/9: check A≤B and A≥B separately. On the other hand, p≥16k−12A−15B. Thus 50k−5p≥(16k−p)/9, or 434k≥44p as claimed.

```js
const S=[0,1,3,6,7,10,12,13,15,18,21];
const f=g=>S.filter(s=>S.includes(s-g)).length;
const h=(a,b)=>S.filter(s=>S.includes(s-a-b)&&!S.includes(s-a)).length;
for(let g=1;g<=21;g++)
 if(g+6*f(g)<([4,16].includes(g)?16:19))throw Error(g);
if(h(4,4)!==3||h(4,16)!==1)throw Error('triple');
```

This is a universal lower bound on cover size, so applies in particular to the clock obstruction built by CRT. It does not put a bound on prime-tuple occurrences.
