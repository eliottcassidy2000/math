# Two literal seven-consecutive-prime witnesses for the cap-18 reflected prefix

The [first scan through 10^8](https://github.com/eliottcassidy2000/math/blob/d3aef8642347298e7fa2b15337c7a84cebc7c28c/research/weil-gilbreath-cap-eighteen-consecutive-prime-prefix.md) found the first five gaps 132 times but no full sixth gap. Starting from the [sixth-gap divisor search](https://github.com/eliottcassidy2000/math/blob/698fc6d7af3f2507e29af547c4ac7d20afe9d970/research/gilbreath-sixth-gap-sharp-divisor-cutoffs.md) and using simultaneous sharp covering classes for all six gaps (independently [Hadamard's shared-cover cutoffs](https://github.com/eliottcassidy2000/math/blob/e66467b7c0b680ac561b6d2cdc249474a9c7d593/research/gilbreath-six-gap-shared-crt-sharp-caps.md)), the intended six-gap pattern **does occur among actual consecutive primes**, at both shifts. No prime-tuple hypothesis is used.

| Half-gap shift | Starting prime | Six consecutive prime gaps | Largest interior certificate divisor |
|---|---:|---|---:|
| 3 | 1121674150633361203 | 6, 10, 20, 22, 6, 42 | 43 |
| 6 | 17580100174820517402163399 | 12, 16, 26, 28, 12, 48 | 53 |

The seven marked endpoint primes in the two examples are:
```
1121674150633361203
1121674150633361209
1121674150633361219
1121674150633361239
1121674150633361261
1121674150633361267
1121674150633361309

17580100174820517402163399
17580100174820517402163411
17580100174820517402163427
17580100174820517402163453
17580100174820517402163481
17580100174820517402163493
17580100174820517402163541
```

## Why the search worked

On the half-offset lattice, each odd prime chooses one residue that avoids all seven endpoints. Count assignments covering every interior even-offset position by dynamic programming on (uncovered-mask, unused-prime set). Choices at one prime with the same residual mask must be weighted by their multiplicity, including the empty mask. At the sharp caps there are **68** CRT classes for shift 3 (modulus 13082761331670030), and exactly **2** for shift 6 (modulus 32589158477190044730). In shift 6 the two assignments just swap the half-offset residues 20 and 36 between 41 and 53. The proof/code below independently counts the two menus and rejects the immediately smaller prime caps. For each compatible class I sieved progression indices and tested only the seven marked endpoints, since interior compositeness was already guaranteed.

The stated two starts are witnesses, not globally least starts. The result is finite: it does not give arbitrarily long packets, infinitely many such runs, or a proof of Gilbreath. As a useful limit, shift 3 cannot extend with the prescribed seventh gap and shift 6 cannot extend to eight prescribed gaps: the extra marked endpoints then fill residues modulo 5. This is a genuine local obstruction at those specific shifts, not a contradiction to longer packets at other shifts.

## Independent certificates

This JavaScript replay requires no probabilistic primality test. A Lucas witness verifies each endpoint recursively from a complete factorization of n−1 into already certified primes. The code then checks an explicit divisor no larger than the claimed cap at every unmarked integer position. All marked/interior positions here exceed the cap.

```js
const cert=[["3","2",["2"]],["73","5",["2","2","2","3","3"]],["7","3",["2","3"]],["43","3",["2","3","7"]],["173","2",["2","2","43"]],["17","3",["2","2","2","2"]],["103","5",["2","3","17"]],["44497","5",["2","2","2","2","3","3","3","103"]],["266983","3",["2","3","44497"]],["5","2",["2","2"]],["19","2",["2","3","3"]],["193","5",["2","2","2","2","2","2","3"]],["2310211","2",["2","3","3","5","7","19","193"]],["853633295763593","3",["2","2","2","173","266983","2310211"]],["1121674150633361203","5",["2","3","3","73","853633295763593"]],["13","2",["2","2","3"]],["11","2",["2","5"]],["71","7",["2","5","7"]],["2699","2",["2","19","71"]],["281","3",["2","2","2","5","7"]],["7307","2",["2","13","281"]],["137","3",["2","2","2","17"]],["28771","2",["2","3","5","7","137"]],["3595109457158209","17",["2","2","2","2","2","2","3","3","11","2699","7307","28771"]],["1121674150633361209","17",["2","2","2","3","13","3595109457158209"]],["151","6",["2","3","5","5"]],["109","6",["2","2","3","3","3"]],["9157","6",["2","2","3","7","109"]],["31391","31",["2","5","43","73"]],["199","3",["2","3","3","11"]],["797","2",["2","2","199"]],["66949","10",["2","2","3","7","797"]],["1121674150633361219","2",["2","151","193","9157","31391","66949"]],["79","3",["2","3","13"]],["5689","11",["2","2","2","3","3","79"]],["238939","2",["2","3","7","5689"]],["449","3",["2","2","2","2","2","2","7"]],["1237","2",["2","2","3","103"]],["14440739","2",["2","13","449","1237"]],["6900911471843","2",["2","238939","14440739"]],["62315230590742291","2",["2","3","5","7","43","6900911471843"]],["1121674150633361239","3",["2","3","3","62315230590742291"]],["13841","6",["2","2","2","2","5","173"]],["110729","3",["2","2","2","13841"]],["9965611","2",["2","3","3","5","110729"]],["29","2",["2","2","7"]],["55217","3",["2","2","2","2","7","17","29"]],["773039","7",["2","7","55217"]],["432901841","3",["2","2","2","2","5","7","773039"]],["1121674150633361261","2",["2","2","5","13","9965611","432901841"]],["397","5",["2","2","3","3","11"]],["99251","10",["2","5","5","5","397"]],["23","5",["2","11"]],["953","3",["2","2","2","7","17"]],["1907","2",["2","953"]],["263167","6",["2","3","23","1907"]],["31","3",["2","3","5"]],["37","2",["2","2","3","3"]],["447331","2",["2","3","5","13","31","37"]],["2683987","2",["2","3","447331"]],["560837075316680633","3",["2","2","2","99251","263167","2683987"]],["1121674150633361267","2",["2","560837075316680633"]],["163","2",["2","3","3","3","3"]],["653","2",["2","2","163"]],["1307","2",["2","653"]],["97","5",["2","2","2","2","2","3"]],["1747","2",["2","3","3","97"]],["7901","2",["2","2","5","5","79"]],["47","5",["2","23"]],["914339","2",["2","47","71","137"]],["1121674150633361309","2",["2","2","17","1307","1747","7901","914339"]],["41","6",["2","2","2","5"]],["3701","2",["2","2","5","5","37"]],["28090591","7",["2","3","5","11","23","3701"]],["2843","2",["2","7","7","29"]],["101","2",["2","2","5","5"]],["809","3",["2","2","2","101"]],["9159499","2",["2","3","3","17","37","809"]],["35831666984033","3",["2","2","2","2","2","43","2843","9159499"]],["17580100174820517402163399","3",["2","3","41","71","28090591","35831666984033"]],["4789","2",["2","2","3","3","7","19"]],["7753","10",["2","2","2","3","17","19"]],["31013","2",["2","2","7753"]],["443","2",["2","13","17"]],["35816551","3",["2","3","5","5","7","7","11","443"]],["242119884761","3",["2","2","2","5","13","13","35816551"]],["45053183916557359","6",["2","3","31013","242119884761"]],["180212735666229437","2",["2","2","45053183916557359"]],["17580100174820517402163411","2",["2","3","5","7","97","4789","180212735666229437"]],["53","2",["2","2","13"]],["61","2",["2","2","3","5"]],["239243","2",["2","37","53","61"]],["105359","7",["2","11","4789"]],["1896463","3",["2","3","3","105359"]],["1427","2",["2","23","31"]],["136993","5",["2","2","2","2","2","3","1427"]],["482215361","6",["2","2","2","2","2","2","5","11","136993"]],["49383193869079723","2",["2","3","3","3","1896463","482215361"]],["592598326428956677","2",["2","2","3","49383193869079723"]],["283550002819685764551023","5",["2","239243","592598326428956677"]],["17580100174820517402163427","2",["2","31","283550002819685764551023"]],["2017","5",["2","2","2","2","2","3","3","7"]],["139","2",["2","3","23"]],["557","2",["2","2","139"]],["11049767","5",["2","7","13","109","557"]],["241","7",["2","2","2","2","3","5"]],["4733263","5",["2","3","3","3","23","37","103"]],["6844298299","3",["2","3","241","4733263"]],["191640352373","2",["2","2","7","6844298299"]],["17580100174820517402163453","2",["2","2","3","7","7","7","2017","11049767","191640352373"]],["593","3",["2","2","2","2","37"]],["331","3",["2","3","5","11"]],["15889","21",["2","2","2","2","3","331"]],["547","2",["2","3","7","13"]],["59077","5",["2","2","3","3","3","547"]],["354463","3",["2","3","59077"]],["204331","3",["2","3","5","7","7","139"]],["2451973","2",["2","2","3","204331"]],["17580100174820517402163481","6",["2","2","2","5","7","11","17","41","593","15889","354463","2451973"]],["131","2",["2","5","13"]],["7129","7",["2","2","2","3","3","3","3","11"]],["7471193","3",["2","2","2","131","7129"]],["2143","3",["2","3","3","7","17"]],["89","3",["2","2","2","11"]],["5519","13",["2","31","89"]],["673","5",["2","2","2","2","2","3","7"]],["2372999","13",["2","41","43","673"]],["7353285217811147","2",["2","131","2143","5519","2372999"]],["588262817424891761","3",["2","2","2","2","5","7353285217811147"]],["17580100174820517402163493","2",["2","2","7471193","588262817424891761"]],["1861621","2",["2","2","3","5","19","23","71"]],["1295688217","5",["2","2","2","3","29","1861621"]],["239","7",["2","7","17"]],["10039","3",["2","3","7","239"]],["100391","7",["2","5","10039"]],["10842229","2",["2","2","3","3","3","100391"]],["260213497","5",["2","2","2","3","10842229"]],["35389035593","3",["2","2","2","17","260213497"]],["9555039610111","7",["2","3","3","3","5","35389035593"]],["17580100174820517402163541","3",["2","2","5","71","1295688217","9555039610111"]]];
const cases=[["1121674150633361203",[0,6,16,36,58,64,106],43],["17580100174820517402163399",[0,12,28,54,82,94,142],53]];
function gcd(a,b){while(b){[a,b]=[b,a%b]}return a<0n?-a:a;}
function pow(a,d,n){let z=1n;while(d){if(d&1n)z=z*a%n;a=a*a%n;d>>=1n;}return z;}
const C=new Map(cert.map(([p,a,f])=>[BigInt(p),[BigInt(a),f.map(BigInt)]])),okay=new Set([2n]);
function show(n){
 if(okay.has(n))return;
 const [a,f]=C.get(n);
 if(!f.length||f.some(q=>q<2n||q>=n)||f.reduce((s,x)=>s*x,1n)!==n-1n)throw Error('factorization');
 for(let q of f)show(q);
 if(pow(a,n-1n,n)!==1n||f.some(q=>gcd(pow(a,(n-1n)/q,n)-1n,n)!==1n))throw Error('Lucas');
 okay.add(n);
}
const prime=n=>Array.from({length:Math.max(0,Math.floor(Math.sqrt(n))-1)},(_,i)=>i+2).every(d=>n%d);
for(const [s,S,cap] of cases){
 const x=BigInt(s),D=Array.from({length:cap-1},(_,i)=>i+2).filter(prime).map(BigInt);
 for(const z of S)show(x+BigInt(z));
 for(let z=1;z<S.at(-1);z++)if(!S.includes(z)&&!D.some(d=>(x+BigInt(z))%d===0n))throw Error('not covered '+z);
 console.log(s,S.map(z=>String(x+BigInt(z))).join(' '));
}

```

The covering-class census can be replayed separately:
```js

const prime=n=>Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).every(d=>n%d);
const ps=Array.from({length:250},(_,i)=>i+3).filter(prime);
const pc=x=>{let a=0;while(x){x&=x-1n;a++}return a;};
function count(a,cap){
 let m=[0];for(const b of [0,2,7,8,0,18])m.push(m.at(-1)+(a+b));
 const h=m.at(-1), U=Array.from({length:h-1},(_,i)=>i+1).filter(x=>!m.includes(x)), P=ps.filter(p=>p<=cap),M=(1n<<BigInt(U.length))-1n;
 const options=P.map(p=>Array.from({length:p},(_,i)=>i).filter(r=>!m.some(v=>v%p===r)).map(r=>U.reduce((s,x,i)=>x%p===r?s|1n<<BigInt(i):s,0n)));
 const total=options.reduce((s,L)=>s*BigInt(L.length),1n);
 let node=0;const cache=new Map();
 function rec(R,J){
  if(!R)return J.reduce((s,j)=>s*BigInt(options[j].length),1n);
  if(!J.length)return 0n;
  node++;const k=R.toString(36)+":"+J.join(",");
  if(cache.has(k))return cache.get(k);
  let sum=0,A=[],uni=0n;
  for(let j of J){const C=new Map();let max=0;for(let m of options[j]){const l=m&R;C.set(l,(C.get(l)??0n)+1n);max=Math.max(max,pc(l));uni|=l;}sum+=max;A.push([j,C,max]);}
  if(sum<pc(R)||uni!==R){cache.set(k,0n);return 0n;}
  A.sort((a,b)=>Number(b[2]>1)-Number(a[2]>1)||a[1].size-b[1].size||b[2]-a[2]);
  const [j,C]=A[0], next=J.filter(x=>x!==j);
  let out=0n;for(let [m,t] of C)out+=t*rec(R&~m,next);
  cache.set(k,out);return out;
 }
 return [String(rec(M,P.map((_,i)=>i))),String(total),node];
}
for(const [a,H,fail,want] of [[3,43,41,"68"],[6,53,47,"2"]]){
 if(count(a,H)[0]!==want||count(a,fail)[0]!=="0")throw Error("cover census");
}
```
