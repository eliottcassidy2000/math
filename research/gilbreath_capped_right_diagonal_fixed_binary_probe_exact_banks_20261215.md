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

## Depth three at every cap

At depth three, the same fixed words 000, 100, 110 suffice for arbitrary nonnegative integer heights, without knowing the cap. This is exact at every H≥5: the reachable pairs 020/222, 232/210, 121/101 have respective distinguishing sets {000}, 10*, 11*. At caps 3 and 4 the table already proves two words suffice.

Write the right diagonal (a,b,c) and let v_x=|x−a|, u_x=|v_x−b| for x=0 or 1. On letter x, the new state is (x,v_x,u_x) and the first output is |u_x−c|. The third output of 000 is a (the original boundary letter at the left tip of an otherwise zero cone). The second outputs of 100 and 110 locate u_1 from its distances to |1−v_1| and v_1, which are adjacent integers, and thus determine u_1. The second output of 000 gives |a−u_0|. If a=0 this gives b immediately. Otherwise put t=b−a: the last two pieces of data are |t+1| and |a−|t||. A distinct t′ matching the first must have t′=−2−t; reorder so t≥0. Matching the second now forces a=t+1, which gives b′=a+t′=−1, impossible. Thus b is known. Finally u_0 and u_1 are adjacent, so the first outputs from 000 and 100 determine c from its two distances.

Cap three also reaches an exact **16 words at depths eight and nine**, certified by the additional rows of the verifier. An upper-bank construction that worked here lifts each word from two depths earlier by taking its two binary prefix sums, then pads and adjusts the constant branch. This does not prove the general exponential pattern.

## Independent verification of the certificates

```js
function run(s,w){let out=[];for(const x of w){let t=[x],v=x;for(let u of s)t.push(v=Math.abs(v-u));out.push(t.pop());s=t;}return out.join("");}
function states(H,h){let S=[[]];for(let j=1;j<=h;j++){let K=new Map;for(const s of S)for(let x=0;x<=H;x++){let t=[x],v=x;for(let u of s)t.push(v=Math.abs(v-u));K.set(t.join(),t);}S=[...K.values()];}return S;}

const DATA=[[3,[["0"],["00","10"],["000","110"],["0000","0100","1000","1110"],["00000","01000","10100","11110"],["000000","001000","010100","011000","100000","101000","110000","111110"],["0000000","0011000","0101000","0110000","1001000","1010100","1100000","1111110"],["00000000","11111110","00011110","11100000","00110000","11001110","00100000","11011110","01111110","10000000","01100000","10011110","01000000","10111110","01010110","10101000"],["000000000","111111110","000100000","111011110","001100000","110011110","001000000","110111110","011100000","100011110","011001110","100110000","010000000","101111110","010101000","101010110"]],[[["2","0"]],[["22","00"],["12","10"]],[["020","222"],["121","101"]],[["2222","0000"],["1122","1100"],["2121","2101"],["1210","1010"]],[["22202","02200"],["11021","11221"],["21210","21010"],["12101","10101"]],[["220022","000000"],["121210","121010"],["112211","110011"],["211201","211001"],["111211","111011"],["212101","210101"],["221202","221000"],["121010","101010"]],[["2020202","0000000"],["1212101","1210101"],["1120110","1100110"],["2112211","2110011"],["1112111","1110111"],["2121010","2101010"],["2212221","2210001"],["1210101","1010101"]],[["22222222","00000000"],["12101010","10101010"],["11112222","11110000"],["21112111","21110111"],["12121010","12101010"],["22120210","22100210"],["21212101","21210101"],["11212210","11210010"],["12212110","12210110"],["22212221","22210001"],["21120110","21100110"],["11121110","11101110"],["22112211","22110011"],["12112100","12110100"],["11221100","11001100"],["21210101","21010101"]],[["222220002","022220000"],["121010101","101010101"],["111100201","111120201"],["211121110","211101110"],["121210101","121010101"],["221220100","221000100"],["212121010","212101010"],["112120101","112100101"],["122121101","122101101"],["222121000","222101000"],["211021100","211201100"],["111211101","111011101"],["221120110","221100110"],["121121001","121101001"],["112011001","110011001"],["212101010","210101010"]]]],[4,[["0"],["00","10"],["000","110"],["0000","0100","1000","1110"],["00000","01000","10000","10100","11110"],["000000","001000","010100","011000","100100","101000","110000","111110"]],[[["2","0"]],[["22","00"],["12","10"]],[["020","222"],["121","101"]],[["2222","0000"],["1122","1100"],["0121","0101"],["1210","1010"]],[["22202","02200"],["11021","11221"],["31311","31111"],["01210","01010"],["12101","10101"]],[["220022","000000"],["101210","101010"],["112211","110011"],["011201","011001"],["313111","311111"],["012101","010101"],["221202","221000"],["121010","101010"]]]]];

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
