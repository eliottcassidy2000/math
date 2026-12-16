# Sharp small-divisor covers of all six gaps at the two surviving shifts

The [sixth-gap cutoff](https://github.com/eliottcassidy2000/math/blob/698fc6d7af3f2507e29af547c4ac7d20afe9d970/research/gilbreath-sixth-gap-sharp-divisor-cutoffs.md) clears one gap of a seven-mark cap-18 prefix. Requiring the **same start to clear every one of its six gaps** changes the least possible largest divisor from 29 to **43** for a=3 and from 31 to **53** for a=6. At each minimal cap every odd prime at or below the cap is necessary. Here a divisor cover is periodic and unconditional; primality of the marks on such a progression is not established.

Work in half-offsets. The marks M are cumulative sums of (0,a,a+2,a+7,a+8,a,a+18); thus M₃={0,3,8,18,29,32,53} and M₆={0,6,14,27,41,47,71}. The actual integers are s+2x at even offsets and have odd start s. All odd offsets are automatically even. A residue r at odd prime p covers the half-offsets x=r mod p provided that residue misses every mark. Set s=−2r mod p. All congruences can be combined, and for sufficiently large s the divisors are proper.

Certificates written as p:r in HALF-offsets:
* a=3: 3:1, 5:1, 7:5, 11:6, 13:9, 17:10, 19:4, 23:15, 29:1, 31:14, 37:20, 41:2, 43:24.
* a=6: 3:1, 5:3, 7:2, 11:2, 13:4, 17:15, 19:7, 23:16, 29:21, 31:29, 37:5, 41:20, 43:11, 47:12, 53:36.

The replay branches on an uncovered target with the fewest still available prime-residue choices. Every cover must use one of those choices. After using a prime once it cannot be used at another residue; the future state is precisely the uncovered set and used-prime set. Two sound prunes: the union of all available masks must contain every remaining target, and the sum of their largest per-prime sizes cannot be below the remaining target count. At 3 and 5 there is only one residue avoiding the marks, so include it in advance unless that prime is explicitly forbidden.

```js
const prime=p=>p>=2&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(q=>p%q);
function cover(a,cap,omit=0){
 let M=[0];for(const b of [0,2,7,8,0,18])M.push(M.at(-1)+a+b);
 const P=Array.from({length:cap+1},(_,i)=>i).filter(p=>p>2&&prime(p)&&p!==omit);
 const R=p=>Array.from({length:p},(_,r)=>r).filter(r=>M.every(x=>x%p!==r));
 const force=P.filter(p=>p<=5).map(p=>{const r=R(p);if(r.length!==1)throw Error("force");return [p,r[0]]});
 const o=Array.from({length:M.at(-1)-1},(_,i)=>i+1)
    .filter(x=>!M.includes(x)&&force.every(([p,r])=>x%p!==r));
 const entries=P.filter(p=>p>5).map(p=>R(p).map(r=>[p,r,o.reduce((m,x,i)=>x%p===r?m|1n<<BigInt(i):m,0n)]).filter(x=>x[2]));
 const n=o.length,k=entries.length,all=(1n<<BigInt(n))-1n;
 const by=o.map((_,i)=>entries.flatMap((v,j)=>v.filter(x=>x[2]>>BigInt(i)&1n).map(x=>[j,x])));
 const pc=x=>{let c=0;while(x){c++;x&=x-1n}return c};
 const seen=new Set();
 function f(u,used){
  if(!u)return [];
  const key=(u<<BigInt(k))|BigInt(used);
  if(seen.has(key))return null;seen.add(key);
  let cap=0,rel=0n;
  for(let j=0;j<k;j++)if(!(used>>j&1)){
   let mx=0;for(const [,,b] of entries[j]){const z=b&u;rel|=z;mx=Math.max(mx,pc(z));}cap+=mx;
  }
  if(rel!==u||cap<pc(u))return null;
  let best=null;
  for(let i=0;i<n;i++)if(u>>BigInt(i)&1n){
   const L=by[i].filter(([j])=>!(used>>j&1));if(!best||L.length<best.length)best=L;
  }
  for(const [j,e] of best.sort((a,b)=>pc(b[1][2]&u)-pc(a[1][2]&u))){
   const more=f(u&~e[2],used|1<<j);if(more)return [e.slice(0,2),...more];
  }
  return null;
 }
 const tail=f(all,0);return tail?[...force,...tail]:null;
}
for(const [a,bad,good] of [[3,41,43],[6,47,53]]){
 if(cover(a,bad)!==null||!cover(a,good))throw Error("cap");
 for(let p=3;p<=good;p++)if(prime(p)&&cover(a,good,p)!==null)throw Error("omission");
}
```

## What the cover transfers

The [cap-18 two-ended wheel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-exact-terminal-cap-eighteen-two-ended-wheel.md) treats prime admission. Here that same residue budget must also cover forbidden interior positions, jointly across all six gaps. In [Odlyzko's original computation](https://paperzz.com/doc/9341473/consecutive-primes---american-mathematical-society), a band of 0/2 below a leading 1 propagates certainty over a finite interval. This construction addresses one separate prerequisite for realizing a difficult candidate packet: certificating consecutivity *if* the listed marks are prime. It supplies no leading-one conclusion.

For either cover, put s=s₀+Mt with M twice the product of the named odd primes. The seven marked affine forms in t are jointly admissible: at p|M they are all nonzero, while at p∤M there are at most seven forbidden residues and p is bigger than the cap. The prime-tuples conjecture would therefore give infinitely many consecutive seven-prime packets in each progression. This is a fixed-difference instance, not the nonparallel case of [Green–Tao's linear equations in primes](https://annals.math.princeton.edu/2010/171-3/p08). It gives neither an unconditional packet nor a consequence for the entire Gilbreath array.

## Unconditional witnesses on the two covering progressions

A finite search on the displayed progressions supplies actual consecutive prime packets. These are existence examples, not claims about the first such packets overall or an infinitude:

* a=3: start **10631982430090714327513**, at t=812671 for representative s₀=1695921099377383 and modulus 13082761331670030. Gaps: 6, 10, 20, 22, 6, 42.
* a=6: start **17580100174820517402163399**, at t=539446 for representative s₀=8990934256532743819 and modulus 32589158477190044730. Gaps: 12, 16, 26, 28, 12, 48.

All fourteen endpoints are verified below by exact Lucas primality certificates, not a probable-prime assumption. With complete prime factors q of n−1 verified recursively, the witness has a^(n−1)=1 mod n and gcd(a^((n−1)/q)−1,n)=1 for all q. Thus its order modulo each prime divisor of n is n−1, forcing that divisor to equal n. Interior values are checked for actual named proper divisors. The CRT model now proves both consecutivity events unconditionally but says nothing about the rest of the cap-18 pattern or a global Gilbreath argument.

```js
const data=[[3,["10631982430090714327513","10631982430090714327519","10631982430090714327529","10631982430090714327549","10631982430090714327571","10631982430090714327577","10631982430090714327619"],[[3,1],[5,1],[7,5],[11,6],[13,9],[17,10],[19,4],[23,15],[29,1],[31,14],[37,20],[41,2],[43,24]]],[6,["17580100174820517402163399","17580100174820517402163411","17580100174820517402163427","17580100174820517402163453","17580100174820517402163481","17580100174820517402163493","17580100174820517402163541"],[[3,1],[5,3],[7,2],[11,2],[13,4],[17,15],[19,7],[23,16],[29,21],[31,29],[37,5],[41,20],[43,11],[47,12],[53,36]]]];
const cert={
"3":["2",["2"]],
"5":["2",["2","2"]],
"7":["3",["2","3"]],
"11":["2",["2","5"]],
"13":["2",["2","2","3"]],
"17":["3",["2","2","2","2"]],
"19":["2",["2","3","3"]],
"23":["5",["2","11"]],
"29":["2",["2","2","7"]],
"31":["3",["2","3","5"]],
"37":["2",["2","2","3","3"]],
"41":["6",["2","2","2","5"]],
"43":["3",["2","3","7"]],
"53":["2",["2","2","13"]],
"59":["2",["2","29"]],
"61":["2",["2","2","3","5"]],
"71":["7",["2","5","7"]],
"73":["5",["2","2","2","3","3"]],
"79":["3",["2","3","13"]],
"89":["3",["2","2","2","11"]],
"97":["5",["2","2","2","2","2","3"]],
"101":["2",["2","2","5","5"]],
"103":["5",["2","3","17"]],
"109":["6",["2","2","3","3","3"]],
"127":["3",["2","3","3","7"]],
"131":["2",["2","5","13"]],
"139":["2",["2","3","23"]],
"173":["2",["2","2","43"]],
"191":["19",["2","5","19"]],
"197":["2",["2","2","7","7"]],
"199":["3",["2","3","3","11"]],
"239":["7",["2","7","17"]],
"241":["7",["2","2","2","2","3","5"]],
"271":["6",["2","3","3","3","5"]],
"331":["3",["2","3","5","11"]],
"349":["2",["2","2","3","29"]],
"373":["2",["2","2","3","31"]],
"443":["2",["2","13","17"]],
"541":["2",["2","2","3","3","3","5"]],
"547":["2",["2","3","7","13"]],
"557":["2",["2","2","139"]],
"593":["3",["2","2","2","2","37"]],
"673":["5",["2","2","2","2","2","3","7"]],
"809":["3",["2","2","2","101"]],
"1039":["3",["2","3","173"]],
"1063":["3",["2","3","3","59"]],
"1427":["2",["2","23","31"]],
"1723":["3",["2","3","7","41"]],
"2017":["5",["2","2","2","2","2","3","3","7"]],
"2143":["3",["2","3","3","7","17"]],
"2179":["7",["2","3","3","11","11"]],
"2239":["3",["2","3","373"]],
"2551":["6",["2","3","5","5","17"]],
"2843":["2",["2","7","7","29"]],
"3319":["6",["2","3","7","79"]],
"3539":["2",["2","29","61"]],
"3547":["2",["2","3","3","197"]],
"3701":["2",["2","2","5","5","37"]],
"4049":["3",["2","2","2","2","11","23"]],
"4253":["2",["2","2","1063"]],
"4261":["2",["2","2","3","5","71"]],
"4789":["2",["2","2","3","3","7","19"]],
"5477":["2",["2","2","37","37"]],
"5519":["13",["2","31","89"]],
"6553":["10",["2","2","2","3","3","7","13"]],
"7079":["7",["2","3539"]],
"7129":["7",["2","2","2","3","3","3","3","11"]],
"7753":["10",["2","2","2","3","17","19"]],
"10039":["3",["2","3","7","239"]],
"15889":["21",["2","2","2","2","3","331"]],
"21011":["2",["2","5","11","191"]],
"31013":["2",["2","2","7753"]],
"34129":["11",["2","2","2","2","3","3","3","79"]],
"59077":["5",["2","2","3","3","3","547"]],
"72367":["3",["2","3","7","1723"]],
"100391":["7",["2","5","10039"]],
"104849":["3",["2","2","2","2","6553"]],
"105359":["7",["2","11","4789"]],
"107473":["5",["2","2","2","2","3","2239"]],
"112213":["2",["2","2","3","3","3","1039"]],
"130303":["3",["2","3","3","3","19","127"]],
"136993":["5",["2","2","2","2","2","3","1427"]],
"204331":["3",["2","3","5","7","7","139"]],
"239243":["2",["2","37","53","61"]],
"289469":["2",["2","2","72367"]],
"354463":["3",["2","3","59077"]],
"510361":["13",["2","2","2","3","5","4253"]],
"781819":["2",["2","3","130303"]],
"843679":["3",["2","3","3","11","4261"]],
"1861621":["2",["2","2","3","5","19","23","71"]],
"1896463":["3",["2","3","3","105359"]],
"2003959":["3",["2","3","3","11","29","349"]],
"2372999":["13",["2","41","43","673"]],
"2451973":["2",["2","2","3","204331"]],
"3657539":["2",["2","19","29","3319"]],
"3844949":["2",["2","2","271","3547"]],
"3869029":["6",["2","2","3","3","107473"]],
"4733263":["5",["2","3","3","3","23","37","103"]],
"7471193":["3",["2","2","2","131","7129"]],
"8015837":["2",["2","2","2003959"]],
"9159499":["2",["2","3","3","17","37","809"]],
"10296953":["5",["2","2","2","37","43","809"]],
"10842229":["2",["2","2","3","3","3","100391"]],
"11049767":["5",["2","7","13","109","557"]],
"17961961":["11",["2","2","2","3","5","43","59","59"]],
"28090591":["7",["2","3","5","11","23","3701"]],
"29260313":["3",["2","2","2","3657539"]],
"35816551":["3",["2","3","5","5","7","7","11","443"]],
"147369023":["5",["2","17","127","34129"]],
"154761161":["3",["2","2","2","5","3869029"]],
"260213497":["5",["2","2","2","3","10842229"]],
"453065933":["2",["2","2","11","10296953"]],
"482215361":["6",["2","2","2","2","2","2","5","11","136993"]],
"641196041":["3",["2","2","2","5","19","843679"]],
"1295688217":["5",["2","2","2","3","29","1861621"]],
"2853247583":["5",["2","79","2551","7079"]],
"10631982430090714327513":["5",["2","2","2","3","781819","3844949","147369023"]],
"72346656341129":["3",["2","2","2","13","13","104849","510361"]],
"1584970547121454133":["2",["2","2","5477","72346656341129"]],
"3169941094242908267":["2",["2","1584970547121454133"]],
"10631982430090714327519":["3",["2","3","13","43","3169941094242908267"]],
"18205449366593688917":["2",["2","2","199","8015837","2853247583"]],
"10631982430090714327529":["3",["2","2","2","73","18205449366593688917"]],
"5724941129389":["2",["2","2","3","3","3","3","3","13","453065933"]],
"10631982430090714327549":["2",["2","2","3","154761161","5724941129389"]],
"794024079917155663":["6",["2","3","23","31","289469","641196041"]],
"10631982430090714327571":["2",["2","5","13","103","794024079917155663"]],
"73989571838027":["5",["2","13","17","71","21011","112213"]],
"10631982430090714327577":["3",["2","2","2","17961961","73989571838027"]],
"10631982430090714327619":["2",["2","17","541","2179","2239","4049","29260313"]],
"35831666984033":["3",["2","2","2","2","2","43","2843","9159499"]],
"17580100174820517402163399":["3",["2","3","41","71","28090591","35831666984033"]],
"242119884761":["3",["2","2","2","5","13","13","35816551"]],
"45053183916557359":["6",["2","3","31013","242119884761"]],
"180212735666229437":["2",["2","2","45053183916557359"]],
"17580100174820517402163411":["2",["2","3","5","7","97","4789","180212735666229437"]],
"49383193869079723":["2",["2","3","3","3","1896463","482215361"]],
"592598326428956677":["2",["2","2","3","49383193869079723"]],
"283550002819685764551023":["5",["2","239243","592598326428956677"]],
"17580100174820517402163427":["2",["2","31","283550002819685764551023"]],
"6844298299":["3",["2","3","241","4733263"]],
"191640352373":["2",["2","2","7","6844298299"]],
"17580100174820517402163453":["2",["2","2","3","7","7","7","2017","11049767","191640352373"]],
"17580100174820517402163481":["6",["2","2","2","5","7","11","17","41","593","15889","354463","2451973"]],
"7353285217811147":["2",["2","131","2143","5519","2372999"]],
"588262817424891761":["3",["2","2","2","2","5","7353285217811147"]],
"17580100174820517402163493":["2",["2","2","7471193","588262817424891761"]],
"35389035593":["3",["2","2","2","17","260213497"]],
"9555039610111":["7",["2","3","3","3","5","35389035593"]],
"17580100174820517402163541":["3",["2","2","5","71","1295688217","9555039610111"]]
};
function gcd(a,b){while(b)[a,b]=[b,a%b];return a<0n?-a:a}
function pow(a,e,m){let b=1n;for(;e;e>>=1n,a=a*a%m)if(e&1n)b=b*a%m;return b}
const proved=new Set([2n]);
function check(n){
 if(proved.has(n))return;
 if(n<=2n||!cert[n])throw Error("missing");
 const [a,F]=cert[n],b=BigInt(a),fs=F.map(BigInt);
 if(fs.reduce((v,f)=>v*f,1n)!==n-1n||fs.some(f=>f<=1n||f>=n))throw Error("factorization");
 for(const f of new Set(fs)){
  check(f);if(gcd(pow(b,(n-1n)/f,n)-1n,n)!==1n)throw Error("order");
 }
 if(pow(b,n-1n,n)!==1n)throw Error("Fermat");
 proved.add(n);
}
for(const [a,raw,bank] of data){
 const ns=raw.map(BigInt),s=ns[0];let m=[0n];
 for(const k of [0,2,7,8,0,18])m.push(m.at(-1)+2n*BigInt(a+k));
 if(m.some((d,i)=>s+d!==ns[i]))throw Error("marks");
 for(const n of ns)check(n);
 for(let x=s+1n;x<ns.at(-1);x++)if(!ns.includes(x)){
  if(x%2n===0n)continue;
  if(!bank.some(([p,r])=>x>p&&x%BigInt(p)===0n&&(s+2n*BigInt(r))%BigInt(p)===0n))throw Error("interior");
 }
}
```
