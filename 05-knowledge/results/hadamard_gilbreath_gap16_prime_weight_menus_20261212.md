# The sharp gap-16 words have a four-move arithmetic ledger

This uses the exact [80-word residue bank and finite sieve](https://github.com/eliottcassidy2000/math/commit/3ce76c98b9162d2701a92125ef936483391294c4). The words attain half-gap height five at depth 99 in the residue model. Simultaneous prime realizations have not been found.

## Exact product of shapes, non-product of weights

In the orientation whose marked offsets miss residue 6 modulo 7 (start residue 1), the 40 sets have 95 common sites. The other six sites come from these independent menus:

- one of 12,16;
- one of (106,114,124), (102,114,124), (102,106,120), (106,114,120), (102,114,120);
- one of 252,256;
- one of 532,540.

All 2×5×2×2 combinations occur. Reflection x↦946−x gives the other orientation. The common sites can be cached before reading the choices.

The prime-tuple singular series ranks the words by the exact integer W(S)=product over p≤946 of (p−|S mod p|). The normalizers depend only on the common cardinality 101, and p>946 distinguishes all sites equally. Thus pairwise series ratios are exact rational numbers and have no tail error. There are 40 different weights up to reflection, and the maximum/minimum is about 5.83796. Each menu has a consistent order in every setting of the other menus. But the weight is not separable: replacing offset 12 by 16 multiplies the series by factors ranging from about 1.96927 to 3.51941, depending on the other three choices.

## The skipped sites and consecutivity

Of the 373 even interior offsets not already marked, only 50 or 52 can be added without making the new tuple inadmissible. There are 24 words with 50 and 56 with 52. All the other offsets are forced composite once the start exceeds 946: some prime where the marked set leaves just one allowed start has that skipped site in its remaining class. Within one orientation the eligible skipped offsets have a shared core of 45 and a union of 58. Between 12 and 22 eligible unordered pairs per word are vetoed jointly. This occurs exactly when the two sites consume both allowed residue classes at some prime with two holes.

Under the Hardy–Littlewood prime-tuple asymptotics for this finite family of 101-, 102- and 103-site sets, the fraction of marked tuples that have a skipped prime is asymptotic to J(S)/log X, where J(S) is the sum over eligible x of the ratio of the series for S∪{x} to that for S. Indeed sum single-extension counts and bound the overcount by two-extension counts via Bonferroni. This conclusion does not require a second-order error for the 101-tuple asymptotic. The coefficients have a universal tail over p>946. The best marked-tuple weight has J about 253.47, the worst about 262.14, evaluating the common tail through 200000 (the omitted log is bounded by 102/(200000−103)). Thus the number of eligible skipped sites does not by itself set the penalty. The conditional leading frequency for consecutive windows is still the same as that for marked tuples; the relative rate spread does not go away.

These are local arithmetic identities and a conditional interpretation, not evidence that a residue witness has already occurred among primes.

## Replay

Use the words array from the linked bank and append:


```js
const ps=[];for(let p=2;p<=946;p++)if(ps.every(q=>p%q))ps.push(p);
function offsets(w){const a=[0];for(const c of w)a.push(a.at(-1)+2*Number(c));return a;}
const bank=words.map(w=>{
 const S=offsets(w),sets=ps.map(p=>new Set(S.map(x=>x%p))),holes=sets.map((a,i)=>ps[i]-a.size);
 let W=holes.reduce((x,y)=>x*BigInt(y),1n),J=0,K=[];
 for(let x=2;x<946;x+=2)if(!S.includes(x)){
  const f=sets.map((a,i)=>holes[i]-Number(!a.has(x%ps[i])));if(f.includes(0))continue;
  J+=f.reduce((y,n,i)=>y*(n/holes[i])/(1-1/ps[i]),1);K.push(x);
 }
 let bad=0;for(let i=0;i<K.length;i++)for(let j=i+1;j<K.length;j++){
  const x=K[i],y=K[j];if(ps.some((p,k)=>holes[k]===2&&x%p!==y%p&&!sets[k].has(x%p)&&!sets[k].has(y%p)))bad++;
 }
 const missing7=[...Array(7).keys()].find(x=>!sets[3].has(x));
 return {w,S,W,J,K,bad,missing7};
}).sort((a,b)=>a.W===b.W?0:a.W>b.W?-1:1);
const A=bank.filter(x=>x.missing7===6);
const G=[[12,16],[102,106,114,120,124],[252,256],[532,540]];
const pref=A.map(x=>G.map(g=>g.filter(a=>x.S.includes(a)).join(',')));
const choices=new Set(pref.map(a=>a.join('|')));
if(choices.size!==40||pref[0].map((_,i)=>new Set(pref.map(x=>x[i])).size).join()!=="2,5,2,2")throw Error("menu");
if(A[0].S.filter(x=>A.every(a=>a.S.includes(x))).length!==95)throw Error("common");
let firstRatios=[];
for(let j=0;j<4;j++){let seen=new Map();for(let a=0;a<40;a++)for(let b=0;b<40;b++){
 if(!(pref[a][j]<pref[b][j]&&pref[a].every((x,i)=>i===j||x===pref[b][i])))continue;
 const key=pref[a][j]+':'+pref[b][j],sgn=A[a].W>A[b].W;
 if(seen.has(key)&&seen.get(key)!==sgn)throw Error("context reversal");
 seen.set(key,sgn);
 if(j===0)firstRatios.push(Number((A[b].W*100000000n)/A[a].W)/1e8);
}}
const val=new Set(bank.map(x=>x.W));if(val.size!==40)throw Error('weights');
const gcd=(x,y)=>y?gcd(y,x%y):x,hi=bank[0],lo=bank.at(-1),g=gcd(hi.W,lo.W);
console.log({ratio:[String(hi.W/g),String(lo.W/g)],best:hi.w,worst:lo.w,
 eligible:bank.reduce((o,x)=>(o[x.K.length]=(o[x.K.length]||0)+1,o),{}),
 minVeto:Math.min(...bank.map(x=>x.bad)),maxVeto:Math.max(...bank.map(x=>x.bad)),
 localPenalty:[hi.J,lo.J],firstRatios:[Math.min(...firstRatios),Math.max(...firstRatios)]});
```
