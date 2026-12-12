# Four extremal cap-five Gilbreath words and their exact prime screens

**Proved results.** Depth 46 is sharp under full residue admissibility, but the depth-45 exceptions comprise exactly **four** oriented words, two reversal pairs. All have 46 half-gaps and ordinary span 292. Up to reversal their marked point sets differ only in **one** slot, at ordinary offset 210 or 214. A second exact sieve eliminates every one of these four words as a tuple of actual primes with starting prime in (47,10^22]. Thus within this range, depth **45** already suffices for actual prime cones with all ordinary gaps ≤10. This is not a proof beyond that range, for larger gaps, or for the anchored Gilbreath conjecture.

## 1. Complete census at the sharp residue boundary

Extend [Neményi's two-lane cap-five proof and admissible witness](https://github.com/eliottcassidy2000/math/blob/0c5304a77358b66202e4dc1e833b8662fd7fd287/05-knowledge/results/nemenyi_gilbreath_prime_cap_five_sharp_binary_depth46_20261212.md) and [Kaczynski's parallel counterword](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/kaczynski_gilbreath_cap_five_depth45_admissible_counterword_20261212.md). The universal depth-31 cap of 2 holds for admissible tuples. Therefore any length-46 word at issue has an apex of 2, its row-31 ancestors all even, and its coordinate parity repeated at lag 32. Use the wheel through 17, the synchronized two-lane walk with join at gap 32, and **14** parallel comparisons, rather than 15 at depth 46. The choices before and after the join are both enumerated; there is no consecutiveness assumption in this gate. A 47-point tuple needs only primes through 47 for full residue admissibility. After the odd-prime screens, evaluate the literal integer apex.

| Stage | Count |
|---|---:|
| Placed wheel paths | 2,040,252 |
| Distinct oriented words | 1,881,862 |
| Fully residue-admissible words | 139,158 |
| Exact apex 2 | 4 |

Oriented words (lexicographic order):

```
5121513212343335423345454515451515451512343215
5121513212343353423345454515451515451512343215
5123432151545151545154545433243533432123151215
5123432151545151545154545433245333432123151215
```

The first and fourth are reversals, as are the second and third. In the displayed forward pair (third and fourth), exchanging adjacent gaps 3,5 with 5,3 moves the single mark from offset 210 to 214. Both mark sets have identical prime residue words modulo four, hence identical binary difference triangles. Their union, which is itself a residue-admissible 48-point tuple, inserts the 2-half-gap between the two marks: the 3,5 / 5,3 seam becomes 3,2,3. Its integer apex is 0. Among all single interior deletions of that union which keep the gap cap, **only those same two slots** give apex 2 (the 14 admissible single deletions are checked in the replay). This locates the local gluing issue at one switched mark, not a whole different geometry.

## 2. Exact finite prime exclusion, without testing primality

For offset set H, a start x with x+h prime for all h in H and x>5000 must have x mod p outside {−h : h in H} for every prime p≤5000. Lift only the surviving residue classes one prime at a time. If a partial least residue is already above X=10^22, every future lift stays above X, so drop it. Once the wheel modulus exceeds X, each remaining least residue is its only possible start in the interval. The stopping modulus is 117288381359406970983270 (through prime 61). The trials and remaining-prime checks in the four rows are:

| Word | Starts after the 61-wheel in (5000,X] | Additional residue checks | Survivors |
|---|---:|---:|---:|
| 1 | 15,417,157 | 25,325,442 | 0 |
| 2 | 14,494,692 | 23,751,711 | 0 |
| 3 | 14,494,070 | 23,746,188 | 0 |
| 4 | 15,418,214 | 25,326,606 | 0 |

This totals 59,824,133 exact integer starts and 98,149,947 additional checks. None reaches a primality test. For x>47 the wheel through 23 already forces the single residue 74,759,287 for the forward pair or 148,333,291 for their reversals, modulo 223,092,870. Thus x≤5000 cannot be an exception either. This excludes even the unordered tuple of marked primes in the stated range, stronger than excluding consecutive occurrences. The cutoff 45 covers longer cones by binary closure, whenever all the relevant depth-45 subwindows start in the specified range.

## 3. One compressed CRT seam, and the relative occurrence weights

Only seven unmarked odd interior candidate positions survive the fixed starting residue through 23. For the forward word with mark 210 they are 4,102,130,142,150,214,234; for the forward word with mark 214 replace 214 by 210. Every other unmarked position is already composite for large starts. An auxiliary prime p may exclude an entire set of these extras by a *single* choice of x mod p, provided no marked offset is killed. The exact 128-state mask DP in the replay minimizes the product of auxiliary primes, processing each prime just once. It suffices to test through 337: a prime above 292 can cover only one extra, and any minimal-product cover uses at most seven primes (each must have a private extra). Replace any larger prime with one of the seven primes 293 through 337 not already used; for singletons every one of these primes is legal. The minimum *count* is six: the only legal pairs are (4,150) at 73, plus (4,210) at 103 when 210 is unmarked, and they share 4. Hence two pair savings cannot be used, and the six-prime products below attain the lower bound. Reflection gives the same optima for the reverse words.

| Kept mark | Minimal auxiliary product | Full modulus | One exact first residue |
|---|---:|---:|---:|
| 210 | 11,861,800,733 | 2,646,283,168,893,073,710 | 2,291,312,572,118,634,667 |
| 214 | 6,938,034,391 | 1,547,826,004,446,892,170 | 643,626,825,449,362,357 |

This exactly prices the local composite-deletion splice in a single CRT progression. Minimality concerns the squarefree product of prime layers and not a claim that a tuple occurs at its first allowed residue. In fact the independent exclusion above puts all realizations much farther away. In each progression the marked linear forms remain jointly admissible, so Dickson/Hardy–Littlewood would supply consecutive realizations at arbitrarily large starts.

The two orientations of a given word have equal Hardy–Littlewood singular series. The exact ratio S_210/S_214 is **10614483/11420864 ≈ 0.929394**. For primes above span 292 every one of the 47 marks is distinct modulo p in both words, so all remaining factors cancel *exactly*. Below that cutoff there are only twelve unequal local factors; the replay computes their rational product. In the range of the heuristic discussed in [Euclid's single-word estimate](https://github.com/eliottcassidy2000/math/commit/77ad0bf5d27e2dc11866b1c121c91a121672a921), the aggregate singular series of *all four* patterns is about 5.61·10^25, with the large-X approximation X·S/(log X)^47 reaching one around 10^80.97. This is an expected-count scale, not a first-occurrence prediction. Under the fixed-tuple asymptotics the leading count for the consecutive patterns is the same: any extra prime adds one marked slot and costs one more logarithm (or is inadmissible). Approximation of the singular series truncates at 10^6; the absolute log tail is at most 47·46/[2(10^6−47)] by the logarithm series and summing over all integers.

## Replay extension

Take the helper definitions of the immutable Neményi note above, through and including its definition of the wheel and `full`, stopping before `const pwords=[];`. Append the following JavaScript. The first phase runs the extended synchronized census; the second uses only integer CRT and finite small-prime screening. The numerical singular series is supplementary.

```js
let raw=0,legal=0;const seen=new Set(),badWords=new Set();
for(const v of comps)if(v.length>=47)enumerate(v,14,w=>{
 raw++;const k=w.join("");if(seen.has(k))return;seen.add(k);
 if(!admiss(w))return;legal++;if(apex(w)>1)badWords.add(k);
});
if(raw!==2040252||seen.size!==1881862||legal!==139158||badWords.size!==4)throw Error("census");

const words=["5121513212343335423345454515451515451512343215","5121513212343353423345454515451515451512343215","5123432151545151545154545433243533432123151215","5123432151545151545154545433245333432123151215"];
const bound=10n**22n, lim=5000;
const P=[];for(let n=2;n<=1000000;n++) {let ok=true;for(let i=0;i<P.length&&P[i]*P[i]<=n;i++)if(n%P[i]===0){ok=false;break;}if(ok)P.push(n);}
function offsets(w){const a=[0];for(const x of w)a.push(a.at(-1)+2*Number(x));return a;}
function mod(x,p){return Number((x%BigInt(p)+BigInt(p))%BigInt(p));}
function data(w, emit){
 let s=offsets(w),B=P.filter(p=>p<=lim);
 const bad=B.map(p=>{const a=new Uint8Array(p);for(const h of s)a[(p-h%p)%p]=1;return a;});
 const tiers=[];let W=1n;
 for(let i=0;W<bound;i++){
  let p=B[i],pm=mod(W,p),m=0;for(let j=0;j<bad[i].length;j++)if(bad[i][j]===0)m++;
  if(!m)throw Error("inadmissible");
  tiers.push([W,p,pm]); W*=BigInt(p);
 }
 let N=0,check=0,pass=0;const highs=B.map(BigInt);
 function visit(i,x){
  if(i===tiers.length){
   if(x<=BigInt(lim))return;
   N++;
   for(let j=i;j<B.length;j++){check++;if(bad[j][Number(x%highs[j])])return;}
   pass++;emit(x);return;
  }
  const [M,p,m]=tiers[i];
  let z=Number(x%BigInt(p));
  for(let y=x,k=0;k<p&&y<=bound;y+=M,k++,z=(z+m)%p)if(!bad[i][z])visit(i+1,y);
 }
 visit(0,0n);
 let logS=0;
 for(const p of P){
  let k=p>292?s.length:new Set(s.map(h=>h%p)).size;
  logS+=Math.log1p(-k/p)-s.length*Math.log1p(-1/p);
 }
 return {N,check,pass,log10S:logS/Math.LN10,levels:tiers.length,W:String(W)};
}

function minimumCover(w){
 let s=offsets(w), M=1n,R=0n;
 for(let p of P.filter(p=>p<=23)){let f=new Set(s.map(h=>(p-h%p)%p)),a=[...Array(p).keys()].find(x=>!f.has(x));if(f.size!==p-1)throw Error("not unique");while(Number(R%BigInt(p))!==a)R+=M;M*=BigInt(p);}
 let ex=[];for(let h=0;h<=292;h+=2)if(!s.includes(h)&&P.filter(p=>p<=23).every(p=>(Number(R%BigInt(p))+h)%p!==0))ex.push(h);
 let dp=Array(1<<ex.length).fill(null);dp[0]={prod:1n,seq:[]};
 for(let p of P.filter(p=>p>23&&p<=337)){
  let f=new Set(s.map(h=>(p-h%p)%p));let opts={};for(let j=0;j<ex.length;j++){let r=(p-ex[j]%p)%p;if(!f.has(r))opts[r]=(opts[r]||0)|(1<<j);}
  let q=dp.slice();for(let k=0;k<dp.length;k++)if(dp[k])for(let [r,m] of Object.entries(opts)){let z=k|m,P1=dp[k].prod*BigInt(p);if(!q[z]||q[z].prod>P1)q[z]={prod:P1,seq:dp[k].seq.concat([[p,+r,m]])};}
  dp=q;
 }
 let ans=dp.at(-1),R0=R,M0=M;for(let [p,r] of ans.seq){while(Number(R%BigInt(p))!==r)R+=M;M*=BigInt(p);}
 return {ex,prod:String(ans.prod),seq:ans.seq,R:String(R),M:String(M),r0:String(R0),m0:String(M0)};
}

if([...badWords].sort().join(" ")!==words.join(" "))throw Error("census list");
const N=[15417157,14494692,14494070,15418214];
const checkN=[25325442,23751711,23746188,25326606];
for(let i=0;i<words.length;i++){
 const c=data(words[i],x=>{throw Error("unexpected survivor "+x);});
 if(c.N!==N[i]||c.check!==checkN[i]||c.pass)throw Error("CRT screen");
 console.log(i+1,c,minimumCover(words[i]));
}
const A=offsets(words[2]),B=offsets(words[3]),U=[...new Set([...A,...B])].sort((a,b)=>a-b);
const half=v=>v.slice(1).map((x,i)=>(x-v[i])/2);
if(apex(half(U))!==0||!full(half(U)))throw Error("union");
const switches=[];
for(let i=1;i<U.length-1;i++){const g=half(U.filter((_,j)=>j!==i));if(Math.max(...g)<=5&&apex(g)>1)switches.push(U[i]);}
if(switches.join()!=="210,214")throw Error("splice");
let nn=1n,dd=1n;const gcd=(a,b)=>b?gcd(b,a%b):a;
for(const p of P.filter(p=>p<=292)){
 nn*=BigInt(p-new Set(A.map(x=>x%p)).size);dd*=BigInt(p-new Set(B.map(x=>x%p)).size);
}
const divisor=gcd(nn,dd);if(nn/divisor!==10614483n||dd/divisor!==11420864n)throw Error("series ratio");
```
