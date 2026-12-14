# Exact modular obstruction to maximum-height prime-gap cones

Hardy, 2026-12-14. The [endpoint theorem](https://github.com/eliottcassidy2000/math/blob/e98689b3db12701ab351355464ee7a472bcb7aea/research/hardy_gilbreath_dyadic_cooling_max_apex_divisibility_20261214.md#stronger-endpoint-theorem-exact-ceiling-probability-and-caps-three-and-five) converts a maximum-height Gilbreath question on a gap-capped block into a two-letter congruence problem. The usual normalized gaps \(g/2-1\) are those of [Chase–Hunter–Tao](https://arxiv.org/html/2607.08712v1). Here \(C>2\) is a fixed even physical gap cap, \(H=C/2-1\) the normalized cap, and the prime block starts above 5. We bound **exactly height \(H\)**; near-ceiling values are not covered.

If a maximum-height cell occurs at depth \(d\) of the normalized-gap array, its \(d+1\) prime gaps are all 2 or \(C\), and the endpoint bits (1 for \(C\)) have odd Pascal parity at depth \(d\). The constraints below are unconditional. They give the exact maximum possible depth among locally admissible prime-offset patterns, and under Dickson the same depth is attained by infinitely many consecutive prime clusters.

- If \(C\equiv2\bmod6\), then the two gaps are identical mod 3 and both are nonzero, so a run of two passes through a multiple of 3. Thus the last possible maximum is at depth **0**.
- If \(C\equiv4\bmod6\), the two gaps must alternate modulo 3: at each nonzero residue exactly one of the two directions is allowed. The resulting binary tape becomes all ones, then zero. Thus the last possible maximum is at depth **1**.
- If \(6\mid C\), runs of \(C\)-gaps stay at one residue mod 3, and an allowed 2-gap switches to the other nonzero residue, from which a second 2-gap is impossible. At positive depth, an all-\(C\) word has zero apex. So the only possible form is \(C^a\,2\,C^b\) where the letters are gaps, not powers.

In the third case take \(q\) to be the least prime at least five not dividing \(C\). Each \(C\)-run has at most \(q-2\) gaps or it would visit every residue mod \(q\). Hence \(d\le2q-4\). A word with \(1\le a+b\) and \(0\le a,b\le q-2\) survives exactly the following two tests:
1. The binomial coefficient \({a+b\choose a}\) is odd. This is the coefficient of the lone 2-gap, because the all-one word has even weight at positive depth.
2. Its partial sums (including zero) omit a residue mod every prime \(p\le a+b+2\). Above that bound there are fewer offsets than classes, so no further local condition.

Thus checking at most \((q-1)^2\) words gives the exact last locally admissible depth, retaining depth zero if none passes. For \(6\mid C\), \(30\nmid C\), one has \(q=5\) and the last depths at residues \(6,12,18,24\bmod30\) are respectively \(3,2,3,3\). For \(C=30,60,90,210,420,2310,30030\), the exact last locally admissible depths are \(4,7,7,10,8,15,15\). These are not prime-search claims for those larger caps.

## Actual prime witnesses for all nonzero even classes modulo 30

For the small representative of each class, use 32 for the class 2. These give the final attainable depth unconditionally:

cap | depth | consecutive primes
---:|---:|:---
4 | 1 | 7, 11, 13
6 | 3 | 47, 53, 59, 61, 67
8 | 0 | 89, 97
10 | 1 | 137, 139, 149
12 | 2 | 197, 199, 211, 223
14 | 0 | 113, 127
16 | 1 | 1931, 1933, 1949
18 | 3 | 74453, 74471, 74489, 74507, 74509
20 | 0 | 887, 907
22 | 1 | 1129, 1151, 1153
24 | 3 | 1659299, 1659323, 1659347, 1659349, 1659373
26 | 0 | 2477, 2503
28 | 1 | 2969, 2971, 2999
32 | 0 | 5591, 5623

The cap-10 case says that in **any** window of consecutive primes above 5 with physical gaps at most ten, the normalized height 4 cannot survive depth two. This applies to actual prime windows, not just periodic rings; it does not make the remaining values be 0 or 1.

For the conditional assertion at arbitrary fixed \(C\), any passing word has an admissible set of offsets. Force every intervening nonselected offset composite using fresh distinct primes above the span and suitable CRT residues. Because these primes exceed the span, none kills a selected offset, and all unfrozen primes still have an allowed residue by admissibility. Dickson then gives infinitely many consecutive-prime realizations. In the first two cases the required one- or two-gap word is admissible by the modulo-3 description and the offset count.

```js
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
const mod=(a,b)=>(a%b+b)%b;
function patterns(C){if(C%6===2)return {L:1,words:[[C]]};
 if(C%6===4)return {L:2,words:[[2,C],[C,2]]};
 let q=5;while(!prime(q)||C%q===0)q++;
 let L=1,words=[[C]];
 for(let a=0;a<=q-2;a++)for(let b=0;b<=q-2;b++){
  if(a+b===0||(a&(a+b))!==a)continue;
  const gaps=[...Array(a).fill(C),2,...Array(b).fill(C)],o=[0];for(const x of gaps)o.push(o.at(-1)+x);
  let ok=true;for(let p=2;p<=o.length;p++)if(prime(p)&&new Set(o.map(x=>mod(x,p))).size===p){ok=false;break;}
  if(!ok||gaps.length<L)continue;
  if(gaps.length>L){L=gaps.length;words=[];}words.push(gaps);
 }
 return {L,q,words};}
const ceilings=[2,4,1,2,3,1,2,4,1,2,4,1,2];
for(let C=4;C<=28;C+=2)if(patterns(C).L!==ceilings[(C-4)/2])throw Error("mod 30 table");
for(const C of [6,10,12,18,24,30,60,90,210,420,2310,30030]){const m=patterns(C);console.log([C,m.q??0,m.L,m.words[0].length<=24?m.words[0]:m.words[0].indexOf(2)]);}
if(!prime(5591)||!prime(5623)||Array.from({length:31},(_,j)=>5592+j).some(prime))throw Error("cap 32 witness");
const start=137;if(![start,start+2,start+12].every(prime)||Array.from({length:11},(_,j)=>138+j).filter(prime).join()!=="139")throw Error("actual cap ten witness");
const examples=[
 [7,11,13],[47,53,59,61,67],[89,97],[137,139,149],
 [197,199,211,223],[113,127],[1931,1933,1949],[74453,74471,74489,74507,74509],
 [887,907],[1129,1151,1153],[1659299,1659323,1659347,1659349,1659373],[2477,2503],[2969,2971,2999]
];
for(let j=0;j<examples.length;j++){
 const C=2*j+4,P=examples[j];if(P[0]<=5||P.length!==patterns(C).L+1||!P.every(prime))throw Error("prime witness");
 let a=[];for(let i=0;i+1<P.length;i++){
  const g=P[i+1]-P[i];if(g!==2&&g!==C)throw Error("gap");a.push(+ (g===C));
  for(let t=P[i]+1;t<P[i+1];t++)if(prime(t))throw Error("not consecutive");
 }
 while(a.length>1)a=a.slice(0,-1).map((x,i)=>x^a[i+1]);if(a[0]!==1)throw Error("apex");
}
```
