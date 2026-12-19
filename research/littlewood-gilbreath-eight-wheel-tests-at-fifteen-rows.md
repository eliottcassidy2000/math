# Eight individual Gilbreath wheel tests, even with colors stopping at row 15

December 19, 2026. On the same finite 8,192 half-gap panel, with cap 36 and reconstructed marks starting at 3, consider individual predicates (append/cut, prime), allowing the three primes 3, 5, 7 at cuts 1–14. The minimum is **eight**, and the optimum bank is unique:

| Cut | Test primes |
|---:|:---|
| 5 | 3 |
| 7 | 3 |
| 8 | 5, 7 |
| 10 | 3 |
| 12 | 3, 5 |
| 13 | 3 |

The last allowed cut 14 is unused. Compare [ten when allowing cut 10](https://github.com/eliottcassidy2000/math/blob/607cabe92371164a086bff13d27da72b67e7a112/research/littlewood-gilbreath-eleven-individual-wheel-tests.md) and [Hardy's nine when allowing cut 12](https://github.com/eliottcassidy2000/math/blob/73eeb75b30858fd54e816e585eb93191ce2b5211/research/hardy-gilbreath-eleven-individual-wheel-predicates-sharp.md#wider-menu-later-cuts-help-larger-primes-alone-do-not). Cut 8 mod 3, mandatory at the ten-test optimum for the smaller menu, is not needed here.

## Short-color handoff and long-color lower bound

The eight-test bank and [Riemann's different nine-test bank with a mod-11 predicate](https://github.com/eliottcassidy2000/math/blob/157766d874957285f787af812175dc58241009f5/research/riemann-gilbreath-cut-ten-wheel-eleven-nine-predicates.md) both first clear the same two demands at **append 29**, with only off-wall residues through row 15: the seed is (1,1,2), and all wall values of depths 1–15 are binary. At append 28 both banks leave a bad history. The [established fifteen-row continuation](https://github.com/eliottcassidy2000/abstract-structures/blob/5c4485237baa843be11550a01509a2d6ec1b725b/abstract-concepts/gilbreath-six-wheel-cuts-with-fifteen-off-wall-rows.md) depends on those demands, not on the original wheel that established them. Therefore either bank certifies all 8,191 finite wall depths with that continuation. Wall colors are inferred from the source parities, not read.

For the lower bound, each of 85 explicit bad tapes re-joins the true integer depth-64 diagonal at append 65. The true suffix can therefore be appended without contradicting any later supplied mod-8 color, even with the full off-wall panel through depth 64. Every bank must hit each such tape's named predicate rejection mask. The replay confirms there is just one hitting set of size at most eight, namely the displayed bank; the short-color scan proves this bank sufficient. This is a finite result, not a bound for arbitrary prime sequences or for tests from a larger menu.

## Replay: startup and spliced lower bound

The startup keeps a past-failure flag (incorrect seed or nonbinary early wall), continuing to test off-wall colors after all wheel predicates have been applied. The lower-bound tapes use characters 1–9, a–z, A for half-gaps 1–36, respectively.

```js
function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}
const N=8192, D=15, P=[3,5,7], actual=primePanel();
const subsets=(k)=>Array.from({length:512},(_,mask)=>Array.from({length:9},(_,i)=>i+1).filter(i=>mask&(1<<(i-1)))).filter(x=>x.length===k);
const step=(old,u)=>{
 const d=[u]; for(let j=0;j<Math.min(old.length,D);j++) d.push(Math.abs(d[j]-old[j]));
 return d;
};
const rejects=(p)=>P.some(q=>p!==q&&p%q===0);

function scanTests(T,K){
 const last=Math.max(0,...T.map(([i])=>i)), mods=[...new Set(T.map(x=>x[1]))], M=mods.reduce((x,y)=>x*y,1);
 let d=[],live=[{f:[],p:3,b:false,w:[]}],max=1;
 for(let n=1;n<=K;n++){
  d=step(d,actual[n-1]);let out=new Map(), qs=T.filter(([i])=>i===n).map(x=>x[1]);
  for(const s of live) for(let u=d[0]%8||8;u<=36;u+=8) {
   const p=s.p+2*u;if(qs.some(q=>p!==q&&p%q===0))continue;
   const f=step(s.f,u);
   if(f.some((x,j)=>j&&j!==n-1&&((x-d[j])%8)))continue;
   const b=s.b||(n<=16&&f.at(-1)>1)||(n<=3&&u!==[1,1,2][n-1]),phase=n>=last?0:p<=Math.max(...mods)?p:1+Math.max(...mods)+p%M;
   const key=String.fromCharCode(...f,phase,Number(b));
   if(!out.has(key))out.set(key,{f,p:n>=last?0:p,b,w:[...s.w,u]});
  }
  live=[...out.values()];max=Math.max(max,live.length);
 }
 return [live.find(x=>x.b)?.w??null,max];
}
const bank=[[5,3],[7,3],[8,5],[8,7],[10,3],[12,3],[12,5],[13,3]];
const riemann=[[3,3],[4,3],[5,3],[7,3],[8,3],[8,5],[8,7],[8,11],[10,3]];
for(const B of [bank,riemann])if(!scanTests(B,28)[0]||scanTests(B,29)[0])throw Error("startup deadline");
const packed=["1121a1iz9zi1ajj1rihzqzAi9i12fab9513323315121662123153331321572127","11a1a1aj9ja1ajrhri9jajsi9i9inaj9l9jb2bj9l9i9eea9ab953331321572127","11a9i1ar1ja9izr9ji9rijsa1i9af2b1d1bjajb1d1a1662123153331321572127","11i1a1iz9zi1ajj1rihzqzAi9i12fab9513323315121662123153331321572127","11i9a1ir9zi9ajj9ri1rajka9i1af2b1d1bjajb1d1a1662123153331321572127","11i1q1iz9zi1ajj1rihzqzAi9i12fab9513323315121662123153331321572127","11i9q1ir9ji9ajj9ri1rajka9i1af2b1d1bjajb1d1a1662123153331321572127","11i9a1ir9ji9ajj9ri1rajka9i1af2b1d1bjajb1d1a1662123153331321572127","11i9q1ir9zi9ajj9ri1rajka9i1af2b1d1bjajb1d1a1662123153331321572127","11i9qhir9ji9ajj9ri1rajka9i1af2b1d1bjajb1d1a1662123153331321572127","11i9qhir9zi9ajj9ri1rajka9i1af2b1d1bjajb1d1a1662123153331321572127","11q9yhqrhzq9izr9ji9rijsa1i9af2b1d1bjajb1d1a1662123153331321572127","11yhq1iz9zi1ajj1rihzqzAi9i12fab9513323315121662123153331321572127","11y9qhir9ji9ajj9ri1rajka9i1af2b1d1bjajb1d1a1662123153331321572127","11q9ihqrhzq9izr9ji9rijsa1i9af2b1d1bjajb1d1a1662123153331321572127","11q9i1ar1ja9izr9ji9rijsa1i9af2b1d1bjajb1d1a1662123153331321572127","19i1q9ij9ri1arj1ba1jarAi9a127231513323315121662123153331321572127","11q9i1ab1ja9izr9ji9rijsa1i9af2b1d1bjajb1d1a1662123153331321572127","19q1i9aj1ra12bb1ja9jirsihq9inaj9l9jb2bj9l9i9eea9ab953331321572127","11a9ihqrhzq9izr9ji9rijsa1i9af2b1d1bjajb1d1a1662123153331321572127","19ihq9iz9ri1arj1ba1jarAi9a127231513323315121662123153331321572127","11y9qhir9zi9ajj9ri1rajka9i1af2b1d1bjajb1d1a1662123153331321572127","19q1i9qzhrqhirrhzq9zirsihq9inaj9l9jb2bj9l9i9eea9ab953331321572127","19i1q9iz9ri1arj1ba1jarAi9a127231513323315121662123153331321572127","11ihq1iz9zi1ajj1rihzqzAi9i12fab9513323315121662123153331321572127","19i1a9ij9ri1arj1ba1jarAi9a127231513323315121662123153331321572127","19yhq9iz9ri1arj1ba1jarAi9a127231513323315121662123153331321572127","19a1i9aj1ba1irrhzq9zirsihq9inaj9l9jb2bj9l9i9eea9ab953331321572127","19qhi9aj1ra1irrhzq9zirsihq9inaj9l9jb2bj9l9i9eea9ab953331321572127","11a9i1ab1ja9izr9ji9rijsa1i9af2b1d1bjajb1d1a1662123153331321572127","1hihihijhjihijjhjihjijkihihinaj9l9jb2bj9l9i9eea9ab953331321572127","1pqpqpqrprqpqrrprqprqrsqpqpqvij9t1jrajj9t1i9eea9ab953331321572127","1hq9i1ar1ja9izr9ji9rijsa1i9af2b1d1bjajb1d1a1662123153331321572127","1hq9i1ab1ja9izr9ji9rijsa1i9af2b1d1bjajb1d1a1662123153331321572127","1hqpyhqrhzq9izr9ji9rijsa1i9af2b1d1bjajb1d1a1662123153331321572127","1hyhq1iz9zi1ajj1rihzqzAi9i12fab9513323315121662123153331321572127","1pyhq9ij9ri1arj1ba1jarAi9a127231513323315121662123153331321572127","1pqhypqzhrqhirrhzq9zirsihq9inaj9l9jb2bj9l9i9eea9ab953331321572127","91y9q1ir9zi9ajj9ri1rajka9i1af2b1d1bjajb1d1a1662123153331321572127","1hy9qhir9zi9ajj9ri1rajka9i1af2b1d1bjajb1d1a1662123153331321572127","1pqhy9qzhrqhirrhzq9zirsihq9inaj9l9jb2bj9l9i9eea9ab953331321572127","99qhi9aj1ba1irrhzq9zirsihq9inaj9l9jb2bj9l9i9eea9ab953331321572127","99yhq9iz9ri1arj1ba1jarAi9a127231513323315121662123153331321572127","19i9i9irhri9irj9ja1b2bka1a1af2b1d1bjajb1d1a1662123153331321572127","1hypqhir9ji9ajj9ri1rajka9i1af2b1d1bjajb1d1a1662123153331321572127","1hy1q1iz9zi1ajj1rihzqzAi9i12fab9513323315121662123153331321572127","91a9i1ar1ja9izr9ji9rijsa1i9af2b1d1bjajb1d1a1662123153331321572127","91y9q1ir9ji9ajj9ri1rajka9i1af2b1d1bjajb1d1a1662123153331321572127","99a1i9aj1ba12bb1ja9jirsihq9inaj9l9jb2bj9l9i9eea9ab953331321572127","91a9i1ab1ja9izr9ji9rijsa1i9af2b1d1bjajb1d1a1662123153331321572127","99i1a9iz9ri1arj1ba1jarAi9a127231513323315121662123153331321572127","h9i9i9irhri9irj9ja1b2bka1a1af2b1d1bjajb1d1a1662123153331321572127","99y1q9ij9ri1arj1ba1jarAi9a127231513323315121662123153331321572127","hhy9q1ir9zi9ajj9ri1rajka9i1af2b1d1bjajb1d1a1662123153331321572127","9hy9qhir9ji9ajj9ri1rajka9i1af2b1d1bjajb1d1a1662123153331321572127","1xypqhir9ji9ajj9ri1rajka9i1af2b1d1bjajb1d1a1662123153331321572127","99a1i9aj1ra1irrhzq9zirsihq9inaj9l9jb2bj9l9i9eea9ab953331321572127","91q9i1ar1ja9izr9ji9rijsa1i9af2b1d1bjajb1d1a1662123153331321572127","99i9i9irhri9irj9ja1b2bka1a1af2b1d1bjajb1d1a1662123153331321572127","19qhy9qzhrqhirrhzq9zirsihq9inaj9l9jb2bj9l9i9eea9ab953331321572127","hpqhy9qzhrqhirrhzq9zirsihq9inaj9l9jb2bj9l9i9eea9ab953331321572127","99qhi9aj1ra12bb1ja9jirsihq9inaj9l9jb2bj9l9i9eea9ab953331321572127","p9i1q9ij9ri1arj1ba1jarAi9a127231513323315121662123153331321572127","ppyhq9ij9ri1arj1ba1jarAi9a127231513323315121662123153331321572127","p1i9q1ir9zi9ajj9ri1rajka9i1af2b1d1bjajb1d1a1662123153331321572127","1hq9yhqrhzq9izr9ji9rijsa1i9af2b1d1bjajb1d1a1662123153331321572127","9hypqhir9zi9ajj9ri1rajka9i1af2b1d1bjajb1d1a1662123153331321572127","1hy9q1ir9ji9ajj9ri1rajka9i1af2b1d1bjajb1d1a1662123153331321572127","19a1i9aj1ra1irrhzq9zirsihq9inaj9l9jb2bj9l9i9eea9ab953331321572127","1hy9qhir9ji9ajj9ri1rajka9i1af2b1d1bjajb1d1a1662123153331321572127","19qhi9aj1ra12bb1ja9jirsihq9inaj9l9jb2bj9l9i9eea9ab953331321572127","91i9q1ir9ji9ajj9ri1rajka9i1af2b1d1bjajb1d1a1662123153331321572127","99ihq9iz9ri1arj1ba1jarAi9a127231513323315121662123153331321572127","1hypqhir9zi9ajj9ri1rajka9i1af2b1d1bjajb1d1a1662123153331321572127","99q1i9aj1ba12bb1ja9jirsihq9inaj9l9jb2bj9l9i9eea9ab953331321572127","hhi9q1ir9ji9ajj9ri1rajka9i1af2b1d1bjajb1d1a1662123153331321572127","19q1i9aj1ba1irrhzq9zirsihq9inaj9l9jb2bj9l9i9eea9ab953331321572127","p1212123132123313213234212127231513323315121662123153331321572127","99q1y9qzhrqhirrhzq9zirsihq9inaj9l9jb2bj9l9i9eea9ab953331321572127","hpqhi9aj1ra12bb1ja9jirsihq9inaj9l9jb2bj9l9i9eea9ab953331321572127","phi9qhir9ji9ajj9ri1rajka9i1af2b1d1bjajb1d1a1662123153331321572127","phihihijhjihijjhjihjijkihihinaj9l9jb2bj9l9i9eea9ab953331321572127","ppqpqpqrprqpqrrprqprqrsqpqpqvij9t1jrajj9t1i9eea9ab953331321572127","9pqhi9aj1ra1irrhzq9zirsihq9inaj9l9jb2bj9l9i9eea9ab953331321572127","99q1i9aj1ba1irrhzq9zirsihq9inaj9l9jb2bj9l9i9eea9ab953331321572127"];
const palette="0123456789abcdefghijklmnopqrstuvwxyzA";
function step64(old,u){
 const d=[u];for(let j=0;j<Math.min(old.length,64);j++)d.push(Math.abs(d[j]-old[j]));return d;
}
const masks=[];
for(const word of packed){
 let a=[],d=[],p=3,bad=false,mask=0n;
 if(word.length!==65)throw Error("length");
 for(let n=1;n<=65;n++){
  const u=palette.indexOf(word[n-1]);if(u<1||u>36)throw Error("cap");
  a=step64(a,actual[n-1]);d=step64(d,u);p+=2*u;
  if(d.some((x,j)=>(j===0||j!==n-1)&&((x-a[j])&7)))throw Error("color");
  bad||=d.at(-1)>1;
  if(n<=14)for(let j=0;j<3;j++)if(p!==P[j]&&p%P[j]===0)mask|=1n<<BigInt(3*(n-1)+j);
 }
 if(!bad||!mask||d.some((u,j)=>u!==a[j]))throw Error("splice");
 masks.push(mask);
}
function weight(m){let n=0;for(;m;m&=m-1n)n++;return n;}
masks.sort((a,b)=>weight(a)-weight(b));
const seen=new Set(),good=[];
function dfs(m){
 if(seen.has(m))return;seen.add(m);
 const s=masks.find(x=>!(x&m));if(s===undefined){good.push(m);return;}
 if(weight(m)>=8)return;
 for(let q=s;q;q&=q-1n)dfs(m|(q&-q));
}
dfs(0n);
const want=bank.reduce((m,[i,p])=>m|(1n<<BigInt(3*(i-1)+P.indexOf(p))),0n);
if(good.length!==1||good[0]!==want)throw Error("not unique");
console.log({count:good.length,cost:weight(want),witnesses:masks.length,firstAppend:29});

```


## One later bit advances the first certified full-row reset

In the [thirteen-row full-reset model](https://github.com/eliottcassidy2000/math/blob/15dc311a5ebd07b4bc7f461fe4be66e0eea3ce17/research/riemann-gilbreath-eight-wheel-thirteen-rows-full-reset.md), the no-wheel forward scan leaves just **one** off-wall address possibly greater than one at each of rows 81 and 82. Both are read at append **1105**. Row 81's address is column **1023** (zero-based), a dyadic boundary; the calculation does not establish a dyadic cause. The only nonbinary height at that address is 2, while its actual value is 0. Reading just its second binary bit clears **both** rows. Combine this with the already verified wall through row 83; XOR continuation can start at row 81. The number of potentially hot prefixes before/after this extra bit is:

| Row | Before | After |
|---:|---:|---:|
| 78 | 6 | 5 |
| 79 | 5 | 4 |
| 80 | 4 | 3 |
| 81 | 1 | 0 |
| 82 | 1 | 0 |
| 83 | 0 | 0 |

These counts are exact for forward prefixes, not claims that each hot prefix is extendible to a full admissible tape. The upper certificate needs no such claim. The added bit is off the wall. The published thirteen-row startup is unchanged.

```js
const sweep=(extra)=>{function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}
const N=8192, D=83, P=[3,5,7], actual=primePanel();
const subsets=(k)=>Array.from({length:512},(_,mask)=>Array.from({length:9},(_,i)=>i+1).filter(i=>mask&(1<<(i-1)))).filter(x=>x.length===k);
const step=(old,u)=>{
 const d=[u]; for(let j=0;j<Math.min(old.length,D);j++) d.push(Math.abs(d[j]-old[j]));
 return d;
};
const rejects=(p)=>P.some(q=>p!==q&&p%q===0);

const hot=Array.from({length:D+1},()=>[]);
let peak=0,a=[],live=[[]], mark=null;
for(let n=1;n<=N;n++){
 a=step(a,actual[n-1]);const next=new Map();const seen=Array(D+1).fill(0);
 for(const d of live)for(let u=a[0]%8||8;u<=36;u+=8){
  const f=step(d,u);if(extra&&n===1105&&((f[81]^a[81])&2))continue;if(f.some((v,j)=>j&&j<=13&&n!==j+1&&((v-a[j])&7)))continue;
  let key=String.fromCharCode(...f);if(next.has(key))continue;next.set(key,f);
  for(let j=60;j<Math.min(D+1,n-1);j++)if(f[j]>seen[j])seen[j]=f[j];
 }
 for(let j=60;j<Math.min(D+1,n-1);j++)if(seen[j]>1)hot[j].push([n,seen[j]]);
 if(n===1105)mark=a[81];live=[...next.values()];peak=Math.max(peak,live.length);
}
return {peak,hot,mark};};
const before=sweep(false),after=sweep(true);
if(after.mark!==0||before.hot[81].join()!=="1105,2"||before.hot[82].join()!=="1105,2"||after.hot[81].length||after.hot[82].length)throw Error("reset mismatch");
console.log({before:before.hot.slice(78).map(x=>x.length),after:after.hot.slice(78).map(x=>x.length)});
```
