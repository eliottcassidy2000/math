# Fixed binary probe banks for capped absolute-difference states

[Hadamard's pair separation](https://github.com/eliottcassidy2000/abstract-structures/blob/3b4d09d89ddc0fd50e678db72b1c0e4d9f55e53a/abstract-concepts/gilbreath-streaming-right-diagonal-minimal-all-caps.md) shows that any two reachable right diagonals can be separated by a tailored binary continuation of length at most h. Here a fixed bank of binary words must separate **every** pair, even though the true starting state is unknown. Each word is a separate test from a reset copy of the same state, and we retain the entire output transcript. This is an observation model on a supplied bounded alphabet, not a claim about actual primes.

Any continuation can be truncated at h: after h appends all original input letters are outside the length-h retained state. A shorter test can be padded with zeros without losing information. Thus the finite bank universe consists of the 2^h binary words of length h.

## Exact results

| Supplied height cap | h=1 | h=2 | h=3 | h=4 | h=5 | h=6 | h=7 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 1 | 2 | 2 | 4 | 4 | 8 | 8 |
| 4 | 1 | 2 | 2 | 4 | 5 | 8 | not computed |

The number eight at depth seven is not eight appended bits: it is eight separate binary words so that the same original diagonal is identified. The counts at cap three suggest 2^floor(h/2) but the all-depth pattern is unproved. At cap four it already fails at h=5. The cap-three row is also a lower bound for every H≥3 in the displayed depth range, since a higher cap still includes all cap-three starting states while the probes are restricted to binary.

**Upper certificates.** The code lists one successful bank for each case and tests injectivity on every reachable diagonal. The state-enumeration step deduplicates vectors only, never states having the same selected transcript.

**Lower certificates.** For each listed pair form its distinguishing set of words, by checking all 2^h words. These nonempty sets are pairwise disjoint within each case. Every universal bank has to hit every one of them, so it must have at least as many words as there are listed pairs. The certificates avoid assuming that all distance constraints have been classified. For example at depth four, the cap-three pairs 2222/0000, 1122/1100, 2121/2101, 1210/1010 respectively require a word from the four disjoint blocks {0000}, 01**, 10**, 111*. The diagonal strings are heights in low-to-high fold order, not input histories.

One comparison is the [two binary degree-nine packet witnesses](https://github.com/eliottcassidy2000/absolute-shtuka/blob/7e25fcd200601b43a288bb08b44e329991f85bc1/notes/binary-degree-nine-frobenius-two-witness-obstruction-and-census.md): selected counterexamples can certify an entire lower bound. Here the witness sets are disjoint cylinders in the space of binary continuation words, not cyclic shifts of a phase triple. The lower proof also applies to any adaptive policy that is required to choose all its words before any outputs. It does not price adaptive policies.

## Independent verification of the certificates

```js
function run(s,w){let out=[];for(const x of w){let t=[x],v=x;for(let u of s)t.push(v=Math.abs(v-u));out.push(t.pop());s=t;}return out.join("");}
function states(H,h){let S=[[]];for(let j=1;j<=h;j++){let K=new Map;for(const s of S)for(let x=0;x<=H;x++){let t=[x],v=x;for(let u of s)t.push(v=Math.abs(v-u));K.set(t.join(),t);}S=[...K.values()];}return S;}

const DATA=[[3,[["0"],["00","10"],["000","110"],["0000","0100","1000","1110"],["00000","01000","10100","11110"],["000000","001000","010100","011000","100000","101000","110000","111110"],["0000000","0011000","0101000","0110000","1001000","1010100","1100000","1111110"]],[[["2","0"]],[["22","00"],["12","10"]],[["020","222"],["121","101"]],[["2222","0000"],["1122","1100"],["2121","2101"],["1210","1010"]],[["22202","02200"],["11021","11221"],["21210","21010"],["12101","10101"]],[["220022","000000"],["121210","121010"],["112211","110011"],["211201","211001"],["111211","111011"],["212101","210101"],["221202","221000"],["121010","101010"]],[["2020202","0000000"],["1212101","1210101"],["1120110","1100110"],["2112211","2110011"],["1112111","1110111"],["2121010","2101010"],["2212221","2210001"],["1210101","1010101"]]]],[4,[["0"],["00","10"],["000","110"],["0000","0100","1000","1110"],["00000","01000","10000","10100","11110"],["000000","001000","010100","011000","100100","101000","110000","111110"]],[[["2","0"]],[["22","00"],["12","10"]],[["020","222"],["121","101"]],[["2222","0000"],["1122","1100"],["0121","0101"],["1210","1010"]],[["22202","02200"],["11021","11221"],["31311","31111"],["01210","01010"],["12101","10101"]],[["220022","000000"],["101210","101010"],["112211","110011"],["011201","011001"],["313111","311111"],["012101","010101"],["221202","221000"],["121010","101010"]]]]];

for(const [H,rows,cases] of DATA)for(let h=1;h<=rows.length;h++){
 const S=states(H,h),ss=new Set(S.map(s=>s.join("")));
 const lit=s=>[...s].map(Number);
 const words=Array.from({length:1<<h},(_,i)=>lit(i.toString(2).padStart(h,"0")));
 const bank=rows[h-1].map(lit),pairs=cases[h-1];
 const sig=new Set(S.map(s=>bank.map(w=>run(s,w)).join(" ")));
 if(sig.size!==S.length || pairs.length!==bank.length)throw Error("upper");
 const claimed=new Set;
 for(const [a,b] of pairs){
  if(!ss.has(a)||!ss.has(b))throw Error("unreachable");
  const D=words.map((w,i)=>run(lit(a),w)!==run(lit(b),w)?i:-1).filter(i=>i>=0);
  if(!D.length || D.some(i=>claimed.has(i)))throw Error("lower");
  D.forEach(i=>claimed.add(i));
 }
 console.log({H,h,states:S.length,minimum:bank.length});
}
```
