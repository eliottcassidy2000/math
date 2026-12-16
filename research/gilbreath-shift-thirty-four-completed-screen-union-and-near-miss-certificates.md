# Four finished shift-30 screens and exact rejection of both hits

The [partial-wheel replay](https://github.com/eliottcassidy2000/math/blob/49faf486ed82a2b5ab09d9b60041687efc5b3f92/research/gilbreath-shift-thirty-partial-wheel-first-eleven-screen.md) and [five-residue targeted repair](https://github.com/eliottcassidy2000/math/blob/36e8d984a4329a1b82f586cd97c8f98a8e6d890e/research/gilbreath-shift-thirty-targeted-wheel-global-coverage-price.md) now give four completed scans:

| Bank | Trials | Small-prime sieve survivors | All eleven endpoints passed probable primality |
|---|---:|---:|---:|
| cap 59, unpinned | 10,400,000,000 | 14,079,160 | 1 |
| cap 59, five named residues | 7,000,000,000 | 9,421,706 | 1 |
| cap 67 | 8,750,000,000 | 15,935,244 | 0 |
| cap 73 | 12,160,000,000 | 11,656,686 | 0 |

The total is **38,306,193,712 distinct starts** after deduplicating the 3,806,288 repeated trials. None can be an exact consecutive packet. The only two candidate starts are 39838894655667328072908379 and 142527596641716489567115963. They have **certified** extra primes at offsets 64 and 16 respectively. It is unnecessary to certify the eleven proposed endpoints of either rejected candidate. The small-prime sieve and probable-prime test never reject an actual prime in these ranges (this exclusion is for starts above 4001, since the replay skips smaller starts). The evidence does not cover every start in a contiguous magnitude range and does not settle shift 30.

**Targeted replay.** In beam.cpp from the partial-wheel replay add
```cpp
map<int,int> fixed={{5,1},{11,10},{17,5},{31,2},{41,37}};
```
and skip any candidate residue with `fixed.count(p)&&fixed[p]!=r`. Run `beam 59 45000 11` and `search FILE 200000 35000 2011 0 11`. The other three scans use the commands in the original note. The two cap-59 start-class lists are disjoint. Cap 67 adds 8,747,873,018 new starts and cap 73 adds 12,158,320,694. To compute duplicates, match each higher-stride residue to its reduction in a prior lower-stride table: the indices already checked in each prior table form a prefix, so the union length is the maximum of those prefix lengths, not their sum.

**Lucas certificate.** Factor the group order n−1 as the listed product of recursively certified primes q. A witness a satisfies a^(n−1)=1 mod n, and gcd(a^((n−1)/q)−1,n)=1 for every q. This certifies the two extra primes by exact arithmetic.

```js
const data={"N":["39838894655667328072908443","142527596641716489567115979"],"Z":{"2":[0,[]],"3":[2,[["2",1]]],"5":[2,[["2",2]]],"7":[3,[["2",1],["3",1]]],"11":[2,[["2",1],["5",1]]],"13":[2,[["2",2],["3",1]]],"17":[3,[["2",4]]],"19":[2,[["2",1],["3",2]]],"31":[3,[["2",1],["3",1],["5",1]]],"43":[3,[["2",1],["3",1],["7",1]]],"53":[2,[["2",2],["13",1]]],"71":[7,[["2",1],["5",1],["7",1]]],"101":[2,[["2",2],["5",2]]],"137":[3,[["2",3],["17",1]]],"337":[10,[["2",4],["3",1],["7",1]]],"443":[2,[["2",1],["13",1],["17",1]]],"811":[3,[["2",1],["3",4],["5",1]]],"887":[5,[["2",1],["443",1]]],"2791":[6,[["2",1],["3",2],["5",1],["31",1]]],"3041":[3,[["2",5],["5",1],["19",1]]],"5023":[3,[["2",1],["3",4],["31",1]]],"6577":[5,[["2",4],["3",1],["137",1]]],"16747":[2,[["2",1],["3",1],["2791",1]]],"82723":[2,[["2",1],["3",1],["17",1],["811",1]]],"12904789":[2,[["2",2],["3",1],["13",1],["82723",1]]],"1928249581":[2,[["2",2],["3",1],["5",1],["19",1],["101",1],["16747",1]]],"40470102206029":[6,[["2",2],["3",2],["11",1],["53",1],["1928249581",1]]],"39838894655667328072908443":[2,[["2",1],["43",1],["887",1],["12904789",1],["40470102206029",1]]],"5173963689607441":[31,[["2",4],["3",1],["5",1],["7",1],["13",1],["71",1],["101",1],["5023",1],["6577",1]]],"82783419033719057":[3,[["2",4],["5173963689607441",1]]],"2545135654316365885127071":[3,[["2",1],["3",1],["5",1],["337",1],["3041",1],["82783419033719057",1]]],"71263798320858244783557989":[2,[["2",2],["7",1],["2545135654316365885127071",1]]],"142527596641716489567115979":[2,[["2",1],["71263798320858244783557989",1]]]}};
const gcd=(a,b)=>b?gcd(b,a%b):(a<0n?-a:a);
function pow(a,k,n){let b=1n;while(k){if(k&1n)b=b*a%n;a=a*a%n;k>>=1n;}return b;}
const seen=new Set(["2"]);
function check(n){if(seen.has(n))return;const [w,S]=data.Z[n],a=BigInt(w),p=BigInt(n);let f=1n;
 for(const [q,e]of S){check(q);const z=BigInt(q);f*=z**BigInt(e);if(gcd(pow(a,(p-1n)/z,p)-1n,p)!==1n)throw Error(n);}
 if(f!==p-1n||pow(a,p-1n,p)!==1n)throw Error(n);seen.add(n);
}
for(const x of data.N)check(x);
```

Archive parallels: [ten-prime Lucas certificates](https://github.com/eliottcassidy2000/math/blob/6cbe1a8f3e3bbda63a0f49b59f20d01f6c7d86ce/research/gilbreath-shift-fifteen-three-certified-ten-prime-packets.md) establish positives at the smaller shift; [common-start Pareto classes](https://github.com/eliottcassidy2000/math/blob/05f98d480f2c28cdb34375a9aa940a5d95e85e08/research/gilbreath-shift-thirty-common-start-cap73-pareto.md) retain distinct histories; [endpoint-anchored selectors](https://github.com/eliottcassidy2000/math/blob/cf2cb32d719fc466847203e7d383c08cecfbb960/01-canon/theorems/THM-2656-endpoint-anchored-rainbow-selector-moduli-and-reflection-fixed-edge-tax.md) motivate measuring actual progression overlap.
