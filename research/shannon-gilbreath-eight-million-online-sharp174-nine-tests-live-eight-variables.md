# Sharp online row174 through eight million gaps with nine tests and no lookahead

The [seven-test online 191 bound](https://github.com/eliottcassidy2000/math/blob/33cb8c682f665215147d90781821f644b8398415/research/shannon-gilbreath-eight-million-seven-test-online191-exact-jump-ledger.md) and [exact two-factor augmentation](https://github.com/eliottcassidy2000/math/blob/3e76993034176c6c9f210637d7d55b1d77a1b348/research/shannon-gilbreath-eight-million-sharp174-exact-two-prime-augmentation.md) now combine: adding **809 and 5897** to Q7 certifies every intermediate prefix from the established 4,194,304-gap base through 8,388,608 at common binary row174 (for the earlier range the previous row161 certificate is stronger). No future bands, exact raw half-gap magnitudes or endpoint supplied. None of the admissible open paths ever needs a provisional reset beyond174. This is independent of final-prefix pruning and matches the actual tape's sharp final depth.

Base singleton layer 4194302, position 71378569; the tail restart needs only 175 layers. The live open-state peak is 218. The garbage collector sampling observed at most **8 active block variables**; all prior block choices can be forgotten if no longer used by a live diagonal. This is a measurement at collection points, not an assertion that no other intermediate point has more variables. Requests 1135815102, nonterminal pair ops 63282964, 3017799 singleton closures, 670 collections. Final inferred endpoint 148948157.
```
4194304 174 174 174 3 3 870 0 0
4718592 174 174 174 2 66 141530208 83 377940
5242880 174 174 174 1 108 283100784 167 755796
5767168 174 174 174 1 108 424643868 250 1133193
6291456 174 174 174 1 108 566453520 334 1510733
6815744 174 174 174 1 108 708774384 417 1887646
7340032 174 174 174 1 108 850985106 501 2264580
7864320 174 174 174 2 108 993472836 585 2641030
8388608 174 174 174 1 218 1135815102 669 3017799
```

Replay with the complete source from the [live-variable compaction note](https://github.com/eliottcassidy2000/math/blob/1d059a1a127a27fa45a484ba8513e5590fa12560/research/shannon-gilbreath-online-live-variable-compaction.md). For efficiency, replace the initial direct divisibility predicate by this mathematically identical periodic wheel for small primes:
```js
const {lo,hi,lastPrime}=fixture(N),small=[],other=[];
let period=1;
for(let q of Q)if(period*q<=1000000){small.push(q);period*=q}else other.push(q);
let mask=new Uint8Array(period).fill(1);
for(let q of small)for(let j=0;j<period;j+=q)mask[j]=0;
let maxQ=Math.max(...Q);
const allowed=p=>p<=maxQ?Q.every(q=>p===q||p%q):!!mask[p%period]&&other.every(q=>p%q);
```
The direct predicate is used at positions ≤maxQ to retain equality with a testing prime. For larger positions, CRT periodicity gives precisely the same result. Replace final invocation:
```js
const z=onlineTail([3,5,7,11,13,61,151,809,5897],8388608,4194304,174);
if(z.final!==174||z.provisional!==174||z.peak!==218||z.positions.join()!=="148948157")throw Error(JSON.stringify(z));
console.log(z);
```

Finite sharp online certificate; the nine-prime panel is a minimum augmentation of the original seven, not asserted globally minimum for row174.
