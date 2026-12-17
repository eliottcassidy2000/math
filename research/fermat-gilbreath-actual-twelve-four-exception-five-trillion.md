
# Twelve consecutive primes with four gaps of 12

Starting at **3,009,013,774,379**, the twelve prime offsets are
`0,12,18,30,42,48,54,60,72,78,84,90`.
This is the first such run and the only one through 5·10^12. The next gap is 80. Hence the sharp actual starting-height maximum is twelve throughout that cutoff, and the **all-height actual bracket is now 12–14** in this sector. The rule is that full gaps are at most 10 except for at most four 12s, and the adjacent absolute half-gap differences vanish modulo 3. After the small starts, a run with at least three primes has only steps 6 and 12. The solution does not imply Gilbreath.

The run begins one 12-gap before the [second three-defect eleven-prime witness](https://github.com/eliottcassidy2000/math/blob/1db1d4bfd46ade51df5d84263fb0152c2a7e72b0/research/fermat-gilbreath-three-exception-actual-eleven-and-deep-collision.md). It has 12-gap mask 141. As a marked tuple it is weaker than either raw singular-series leader, and its first full CRT guard cutoff is 43, not the global cheapest 41. At this actual start its largest needed *least* divisor among omitted sites is 533,921, at offset 32. Thus three observations must stay separate: prime-tuple ranking, existence or frequency of a small guard certificate, and the first actual unguarded witness. [Exact CRT counts and permanent ranking crossover](https://github.com/eliottcassidy2000/math/blob/23e4c9ec6c410656f2dfa70e6cc2ab85a1bdb3b1/research/fermat-gilbreath-twelve-site-crt-guard-ranking-reversal.md).

## Exact finite check

The [trillion-height census](https://github.com/eliottcassidy2000/math/blob/f53258aec04ce8c1250952873d6549d48bbe9863/research/fermat-gilbreath-four-exception-eleven-actual-trillion-sharp.md) excludes twelve through 10^12. After that all twelve-site prefixes must be among the eight admissible templates. Sieve both orientations separately. Above that cutoff and through 5·10^12 just five placements have every named site prime. Four have intervening primes. Independent trial division confirmed the entire intervals and each next gap; rows below are [start, zero-based template index, intervening-prime offsets, gap after the last marked site].

```js
[[1053186577753,2,[46],4],[1363408800277,3,[46,82],52],[2637244908007,4,[22],10],[3009013774379,0,[],80],[3642961637261,6,[20],2]]
```

For replay, take the initial sieve functions from the above [trillion-height census](https://github.com/eliottcassidy2000/math/blob/f53258aec04ce8c1250952873d6549d48bbe9863/research/fermat-gilbreath-four-exception-eleven-actual-trillion-sharp.md) up to (not including) `let T=[]`, then run:

```js
const T=[];
for(let m=0;m<2048;m++){
 if(m.toString(2).replace(/0/g,"").length>4)continue;
 let L=[0];for(let i=0;i<11;i++)L.push(L.at(-1)+6+6*((m>>i)&1));
 if([5,7,11,13,17,19].every(p=>new Set(L.map(x=>x%p)).size<p))T.push(L);
}
const G=[];
for(let B=1;B<=4;B++)G.push(T.map(L=>search(L,B*1e12+1,(B+1)*1e12)));
const expected=[[[],[],[[1053186577753,[46]]],[[1363408800277,[46,82]]],[],[],[],[]],[[],[],[],[],[[2637244908007,[22]]],[],[],[]],[[[3009013774379,[]]],[],[],[],[],[],[[3642961637261,[20]]],[]],[[],[],[],[],[],[],[],[]]];
if(T.length!==8||JSON.stringify(G)!==JSON.stringify(expected))throw Error(JSON.stringify(G));
const n=3009013774379;let k=92;while(!prime(n+k))k+=2;
if(k!==170)throw Error("continuation");
```
No longer run can start in the cutoff because its first twelve sites would have been one of these exact consecutive runs.
