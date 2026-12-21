# The five-way wheel fiber splits under exact adjacency prices

Take the first primitive five-way fiber at start residue 1066 modulo 1155 and physical offsets 0 through 76, described in the [all-phase census](https://github.com/eliottcassidy2000/math/blob/be889ae7313cd9d565c917dbe1e91771880745a1/research/hadamard-gilbreath-wheel1155-first-primitive-five-global-phase.md). Its five paths are identical as marked fourth-row observations. They do not have the same cost for excluding skipped interior positions.

A guard p:c asks the start to be congruent to −c modulo p. Require distinct additional primes, preserving all selected endpoints. The odd offsets do not enter, since the start is odd. Only the listed even offsets survive the old wheel and are skipped on each path.

| Half-gap word | Skipped offsets surviving 1155 | Minimum new primes | One guard bank p:c |
|---|---|---:|---|
| 3534351513212 | 10, 18, 28, 42, 52 | 4 | 23:10, 17:1, 13:2, 19:4 |
| 3534353313212 | 10, 18, 28, 42, 48 | 4 | 19:10, 23:18, 13:2, 29:13 |
| 5312313353432 | 6, 46, 48, 60, 70 | 5 | 17:6, 19:8, 23:2, 13:8, 29:12 |
| 5334351513212 | 6, 18, 28, 42, 52 | 4 | 19:6, 17:1, 13:2, 23:19 |
| 5334353313212 | 6, 18, 28, 42, 48 | 5 | 17:6, 19:18, 13:2, 23:19, 29:19 |

The lower bound needs no search. To cover two offsets with one prime that prime must divide their difference. In the first, second and fourth lists, every pair with a difference divisible by a prime above 11 contains the same offset (respectively 52, 48, 52). No guard can cover three. Thus at most one double cover can save a prime, requiring four. For the third and fifth lists there are no such pairs, requiring five. Each upper bank in the table covers all holes without covering any selected offset; this is checked by the replay below.

CRT permits positive odd starts in the prescribed progression. Every skip is then composite for sufficiently large starts. Each resulting retained tuple is admissible on that progression: primes dividing the imposed modulus avoid the selected offsets by construction, and every other prime exceeds the number (14) of selected offsets. Thus the prime-tuples conjecture would give infinitely many consecutive-prime realizations of each gap word on its progression. Without that conjecture, simultaneous primality is not proved. This arithmetic statement concerns the gap word itself, not the primality and reconstruction of an earlier four-driver history.

```js
for (const [word,holes,guards] of [["3534351513212",[10,18,28,42,52],[[23,10],[17,1],[13,2],[19,4]]],["3534353313212",[10,18,28,42,48],[[19,10],[23,18],[13,2],[29,13]]],["5312313353432",[6,46,48,60,70],[[17,6],[19,8],[23,2],[13,8],[29,12]]],["5334351513212",[6,18,28,42,52],[[19,6],[17,1],[13,2],[23,19]]],["5334353313212",[6,18,28,42,48],[[17,6],[19,18],[13,2],[23,19],[29,19]]]]){
 let selected=[0];for(let c of word)selected.push(selected.at(-1)+2*Number(c));
 const legal=t=>[3,5,7,11].every(p=>(1066+t)%p);
 const H=Array.from({length:39},(_,i)=>2*i).filter(t=>legal(t)&&!selected.includes(t));
 if(H.join()!==holes.join()||!selected.every(legal)||!H.every(t=>guards.some(([p,c])=>t%p===c))||
 selected.some(t=>guards.some(([p,c])=>t%p===c)))throw Error(word);
}
```
