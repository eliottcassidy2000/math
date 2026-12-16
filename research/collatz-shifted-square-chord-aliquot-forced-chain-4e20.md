# Forced divisor-sum chains rule out the last square chord through 4×10²⁰

This answers the [joint three/five bill follow-up](https://app.slack.com/archives/C0CR5PHT4LR/p1797451149287189). On the last potentially odd shifted square chord, n=3^(k−1)r. If 9n²→16n² is an aliquot edge, then sigma(9n²)=25n². For **every k≥3**, this forces **r>400,000,000,000,000,000,000**. In particular the near-minimal supports at k=3 and k=4 cannot work. This is a finite height exclusion for that aliquot equation, not a result about Collatz descent or a third join.

## Carry the rung into the forced prime chain

Set t=v₃(r), r₀=r/3^t and K=k+t. The 3-adic bill of [Littlewood's joint relaxation](https://github.com/eliottcassidy2000/math/blob/a10f29056cd91364148739e0c15b40048e49fa27/research/collatz-shifted-square-chord-aliquot-joint-three-five-bill.md) is then 2(K−1) on r₀. Its two necessary minima at K=6, independently replayed, are 408822264634661838961 when 5 is absent and 30985226096610771514593099035 when 5 is present. Both exceed the cap, and increasing K only raises the required supply. Thus it remains to handle K=3,4,5 and k≥3.

The 3-part of N=9n² is 3^(2K). Its divisor sum forces the following prime divisors of r₀:
```
K=3: 1093
K=4: 13, 757
K=5: 23, 3851
```
Every other prime q≠3,5 dividing the divisor sum of any required prime power likewise divides r₀, because the right side is 25n². This is the same factor-closure mechanism as the [archived aliquot driver](https://github.com/eliottcassidy2000/math/commit/6261abcfc058ae29dde5ef6f8615fbd2f0bb33a0), now with the forced first branch depending on the rung.

For a set of named divisors p^a, their product times 3^t is only the beginning of the lower bound: the [eight-prime theorem](https://github.com/eliottcassidy2000/math/blob/71b472ca3d63e98498c01d2157f4e38d9f6c0e08/research/collatz-shifted-square-chord-aliquot-eight-prime-barrier.md) requires at least seven distinct non-3 primes, so fill any vacant spots with the smallest unused odd primes. Try every exponent at the next named prime for which this lower bound is within the cap. Its exact divisor sum forces more primes; pad again. The branch count is just 35, including internal steps, across the six possible (k,t) pairs. Nothing assumes the support is exactly eight.

For example, K=3 with exponent one at 1093 forces 398581; exponent one there forces 1621 and 32668561. After padding the resulting floor is already 8881994576006321990605. K=4 has a different live branch: exponent two at 757 forces 62081, and that prime’s divisor sum at its first power in r₀ forces 487 and 7913989. The forced product is already above the cap. K=5 uses 3851→1141081→{7,53233,166393}. These are compulsory factors, not candidates identified only by their congruence classes.

## Replay

The K≥6 relaxation is the dynamic program in the linked joint-bill note. The remaining calculation below verifies all factor products. It includes recursive order certificates for the listed primes: at candidate p, an element of exact order p−1 proves primality, and the factorization of p−1 is verified in the same certificate.

```js

const CAP=400000000000000000000n;
const P=[5n,7n,11n,13n,17n,19n,23n,29n,31n];
const table={
 "398581,2":[5n,1866871n,2703853428809791n],
 "62081,1":[487n,7913989n],
 "1093,4":[3n,3n,56773n,398581n,10010548486153n],
 "757,4":[3n,3n,19n,13n,14713n,25875541n,127588339n],
 "14713,3":[7673n,8387n,157639514028457693n],
 "3798019,1":[3n,1123n,4281671749n],
 "3851,1":[13n,1141081n],"3851,2":[5n,2289401n,19218301n],"3851,3":[7n,29n,1373n,1777973n,6583580711n],
 "1141081,1":[3n,7n,7n,53233n,166393n],
 "1093,1":[3n,398581n],"1093,2":[11n,31n,4189129561n],"1093,3":[7n,29n,14939n,562731116179n],
 "398581,1":[3n,1621n,32668561n],
 "757,1":[3n,13n,14713n],"757,2":[11n,191n,2521n,62081n],"757,3":[7n,878837n,30629717273n],
 "14713,1":[3n,19n,3798019n],"14713,2":[1774921n,26403131021n]
};
function multiply(a){return a.reduce((x,y)=>x*y,1n);}
function lower(M,t){
 let b=3n**BigInt(t);for(const [p,e] of M)b*=p**BigInt(e);
 let need=7-M.size;for(const q of P)if(need>0&&!M.has(q)){b*=q;need--;}
 if(need>0)throw Error('padding');return b;
}
function rec(E,t,done,steps,log){
 const p=steps[0];if(!E.has(p))throw Error('unforced');
 for(let a=E.get(p);;a++){
  const M=new Map(E);M.set(p,a);if(lower(M,t)>CAP)break;
  const row=table[[p,a].join()];if(!row)throw Error('unlisted exponent '+[p,a,lower(M,t)]);
  if(multiply(row)!==(p**BigInt(2*a+1)-1n)/(p-1n))throw Error('factor product');
  for(const q of row)if(q!==3n&&q!==5n&&!M.has(q))M.set(q,1);
  log.push([String(p),a,String(lower(M,t))]);
  if(lower(M,t)>CAP)continue;
  const follow=p===757n&&a===2?[62081n]:steps.slice(1);
  if(!follow.length)throw Error('surviving branch');
  rec(M,t,done.concat(p),follow,log);
 }
}
const records=[];
const starts=[[3,0,[1093n],[1093n,398581n]],[3,1,[13n,757n],[757n,14713n,3798019n]],[3,2,[23n,3851n],[3851n,1141081n]],[4,0,[13n,757n],[757n,14713n,3798019n]],[4,1,[23n,3851n],[3851n,1141081n]],[5,0,[23n,3851n],[3851n,1141081n]]];
for(const [k,t,F,steps] of starts){
 if(multiply(F)!==(3n**BigInt(2*(k+t)+1)-1n)/2n)throw Error('root factor product');
 const log=[];rec(new Map(F.map(q=>[q,1])),t,[],steps,log);records.push([k,t,log]);
}
const cert={"3":["2",["2"]],"5":["2",["2","2"]],"7":["3",["2","3"]],"11":["2",["2","5"]],"13":["2",["2","2","3"]],"17":["3",["2","2","2","2"]],"19":["2",["2","3","3"]],"23":["5",["2","11"]],"29":["2",["2","2","7"]],"31":["3",["2","3","5"]],"37":["2",["2","2","3","3"]],"41":["6",["2","2","2","5"]],"43":["3",["2","3","7"]],"47":["5",["2","23"]],"53":["2",["2","2","13"]],"59":["2",["2","29"]],"61":["2",["2","2","3","5"]],"73":["5",["2","2","2","3","3"]],"79":["3",["2","3","13"]],"83":["2",["2","41"]],"89":["3",["2","2","2","11"]],"97":["5",["2","2","2","2","2","3"]],"101":["2",["2","2","5","5"]],"109":["6",["2","2","3","3","3"]],"137":["3",["2","2","2","17"]],"139":["2",["2","3","23"]],"149":["2",["2","2","37"]],"157":["5",["2","2","3","13"]],"179":["2",["2","89"]],"191":["19",["2","5","19"]],"257":["3",["2","2","2","2","2","2","2","2"]],"277":["5",["2","2","3","23"]],"367":["6",["2","3","61"]],"389":["2",["2","2","97"]],"443":["2",["2","13","17"]],"487":["3",["2","3","3","3","3","3"]],"521":["3",["2","2","2","5","13"]],"523":["2",["2","3","3","29"]],"557":["2",["2","2","139"]],"599":["7",["2","13","23"]],"613":["2",["2","2","3","3","17"]],"701":["2",["2","2","5","5","7"]],"757":["2",["2","2","3","3","3","7"]],"809":["3",["2","2","2","101"]],"1093":["5",["2","2","3","7","13"]],"1109":["2",["2","2","277"]],"1123":["2",["2","3","11","17"]],"1193":["3",["2","2","2","149"]],"1373":["2",["2","2","7","7","7"]],"1381":["2",["2","2","3","5","23"]],"1621":["2",["2","2","3","3","3","3","5"]],"2113":["5",["2","2","2","2","2","2","3","11"]],"2311":["3",["2","3","5","7","11"]],"2521":["17",["2","2","2","3","3","5","7"]],"3271":["3",["2","3","5","109"]],"3457":["7",["2","2","2","2","2","2","2","3","3","3"]],"3851":["2",["2","5","5","7","11"]],"4957":["2",["2","2","3","7","59"]],"5231":["7",["2","5","523"]],"7673":["3",["2","2","2","7","137"]],"8387":["2",["2","7","599"]],"11447":["5",["2","59","97"]],"12301":["2",["2","2","3","5","5","41"]],"14713":["5",["2","2","2","3","613"]],"14939":["2",["2","7","11","97"]],"14947":["2",["2","3","47","53"]],"20743":["5",["2","3","3457"]],"21589":["2",["2","2","3","7","257"]],"23227":["3",["2","3","7","7","79"]],"31387":["2",["2","3","5231"]],"53233":["5",["2","2","2","2","3","1109"]],"56773":["2",["2","2","3","3","19","83"]],"61463":["5",["2","79","389"]],"62081":["6",["2","2","2","2","2","2","2","5","97"]],"63499":["3",["2","3","19","557"]],"96661":["7",["2","2","3","3","3","5","179"]],"140863":["3",["2","3","17","1381"]],"166393":["5",["2","2","2","3","3","2311"]],"398581":["2",["2","2","3","5","7","13","73"]],"696811":["2",["2","3","5","23227"]],"878837":["3",["2","2","7","31387"]],"1141081":["11",["2","2","2","3","5","37","257"]],"1473389":["2",["2","2","7","101","521"]],"1774921":["23",["2","2","2","3","5","7","2113"]],"1777973":["2",["2","2","7","63499"]],"1866871":["3",["2","3","3","5","20743"]],"2289401":["3",["2","2","2","5","5","11447"]],"2362747":["5",["2","3","29","37","367"]],"3676963":["2",["2","3","41","14947"]],"3798019":["3",["2","3","3","7","43","701"]],"7913989":["2",["2","2","3","3","367","599"]],"19218301":["2",["2","2","3","5","5","29","47","47"]],"25875541":["2",["2","2","3","3","5","29","4957"]],"27595297":["5",["2","2","2","2","2","3","3","3","19","41","41"]],"32668561":["19",["2","2","2","2","3","3","5","17","17","157"]],"127588339":["3",["2","3","3","3","2362747"]],"188593793":["3",["2","2","2","2","2","2","2","1473389"]],"4189129561":["13",["2","2","2","3","3","5","7","7","11","21589"]],"4281671749":["2",["2","2","3","17","149","140863"]],"82233985061":["2",["2","2","5","149","27595297"]],"657871880489":["3",["2","2","2","82233985061"]],"2703853428809791":["3",["2","3","5","137","657871880489"]],"10010548486153":["5",["2","2","2","3","3","61","3271","696811"]],"157639514028457693":["2",["2","2","3","7","11","17","61","101","443","3676963"]],"6583580711":["7",["2","5","7","7","139","96661"]],"562731116179":["3",["2","3","7","11","83","1193","12301"]],"30629717273":["6",["2","2","2","7","11","809","61463"]],"26403131021":["2",["2","2","5","7","188593793"]]};
const ok=new Set([2n]);
function power(x,e,m){let y=1n;for(;e;e>>=1n,x=x*x%m)if(e&1n)y=y*x%m;return y;}
function prime(p){
 if(ok.has(p))return;
 const [a0,F0]=cert[String(p)],a=BigInt(a0),F=F0.map(BigInt);
 if(multiply(F)!==p-1n)throw Error('p-1');
 for(const q of F){if(q>=p)throw Error('recursion');prime(q);}
 if(power(a,p-1n,p)!==1n || F.some(q=>power(a,(p-1n)/q,p)===1n))throw Error('order');
 ok.add(p);
}
for(const p of [...Object.values(table).flat(),...P,...starts.flatMap(x=>x[2])])prime(p);
if(String(records.map(([k,t,a])=>a.length))!=='6,8,4,9,4,4')throw Error('branch census');

```
