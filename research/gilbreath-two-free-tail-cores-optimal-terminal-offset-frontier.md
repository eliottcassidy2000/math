# Optimal terminal offset frontier for the two-free-tail Gilbreath sieve

**FINITE-EXACT.** This optimizes only the terminal checks *after* the published small-prime sieve. It neither weakens that sieve nor asserts a uniform prime obstruction.

The [five-core audit through starts of 10^15](https://github.com/eliottcassidy2000/math/blob/15d2d7debba9838fd569f733026ea216814b5ce2/research/gilbreath-five-shared-cores-two-terminal-gaps-free.md) detaches the last two gaps of each window. Its sieve through 1000 leaves eleven starts on two width-13 translations, and none on three width-15 translations. It gives late factor witnesses but does not require the factors to be found in physical order. The [adaptive pivot ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/adaptive-pivot-charging/README.md) suggests charging the *named surviving positions* rather than the count of all cells ever tested.

Here a read is exact primality at a retained wanted offset, measured from the earlier window. The decision is whether a residual start can still have all wanted sites prime. The terminal frontier is:

| Largest offset allowed | Minimum fixed bank | Witness bank |
|---:|---:|---|
| less than 14 | impossible | — |
| 14 through 215 | 3 | 2, 6, 14 |
| 216 or more | 2 | 30, 216 |

The pair (30,216) is the **only** two-offset bank even if every retained wanted site is available. At cap 14 the three-offset bank is unique. For the height lower bound, start 768803923863887 has prime sites at offsets 0, 2, 6, but at offset 14 its entry is `1663 × 462299413027`. In particular, offsets 2 and 6 do not suffice on this particular sieve input. The earlier start cutoff is inherited, not extended. The fixed-bank lower bounds also apply to deterministic adaptive checking in the residual read model where candidate identity is not supplied and the only answer that lets checking continue is “prime”: all continuing paths agree on that answer.

## Exact computation

For each residual row compute the entire list of composite retained sites. A bank excludes all residual rows iff it intersects every such list; the largest of the rows’ first failures gives the earliest physical cap. The recorded first hits and executable replay below certify the transfer. Probable-prime successes are never used as proof: every accepted prime gets a recursive Lucas primality certificate by factoring its predecessor and checking the order conditions. Factoring for certificate generation need not be fast in general; these inputs are bounded.

| Start | First failed offset | Proper factor |
|---:|---:|---:|
| 916958836459577 | 6 | 1019 |
| 768803923863887 | 14 | 1663 |
| 916303659667307 | 0 | 943363 |
| 450909556756427 | 0 | 34511 |
| 665088198507827 | 0 | 5641 |
| 40981089762707 | 2 | 3739 |
| 740937599535227 | 6 | 13212863 |
| 303392822425787 | 0 | 2081 |
| 642987281960117 | 2 | 7193 |
| 699778805709077 | 0 | 2371 |
| 163228539106727 | 0 | 3697 |

```js
const a=[0,2,6,14,30,62,66,74,90,212,216,224,480,482,486,494,510,632,636,644,660,692,696,704];
const b=[0,2,6,14,30,152,156,164,180,212,216,224,510,512,516,524,540,572,576,584,600,722,726,734];
const rows=[
 [a,["916958836459577","768803923863887","916303659667307","450909556756427"]],
 [b,["665088198507827","40981089762707","740937599535227","303392822425787","642987281960117","699778805709077","163228539106727"]],
 ];
function gcd(a,b){while(b){[a,b]=[b,a%b]}return a<0n?-a:a}
function pow(a,e,n){let s=1n;for(;e;e>>=1n,a=a*a%n)if(e&1n)s=s*a%n;return s}
function sprp(n,a){if(n===2n)return true;if(n<2n||!(n&1n))return false;
 let d=n-1n;while(!(d&1n))d>>=1n;
 let x=pow(a,d,n);if(x===1n)return true;
 for(;d<n-1n;d<<=1n,x=x*x%n)if(x===n-1n)return true;
 return false
}
const trial=[2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n];
function rho(n){
 for(const d of trial)if(n%d===0n)return d;
 for(let c=1n;;c++){let x=2n,y=2n,d=1n;
  const f=x=>(x*x+c)%n;
  for(let i=0;i<100000&&d===1n;i++){x=f(x);y=f(f(y));d=gcd(x-y,n)}
  if(d>1n&&d<n)return d
 }
}
const proven=new Set([2n]);
function prime(n){
 if(proven.has(n))return true;
 if(!trial.every(a=>n===a || (a%n!==0n&&sprp(n,a%n))))return false;
 const Q=[...new Set(factor(n-1n))];
 for(const q of Q){
   let ok=false;
   for(let a=2n;a<64n&&a<n;a++){
    if(pow(a,n-1n,n)===1n&&gcd(pow(a,(n-1n)/q,n)-1n,n)===1n){ok=true;break}
   }
   if(!ok)throw Error("uncertified "+n)
 }
 proven.add(n);return true;
}
function factor(n){
 if(n===1n)return [];
 if(prime(n))return [n];
 const d=rho(n);
 return [...factor(d),...factor(n/d)]
}
function analyze(rows){
 const D=rows.flatMap(([off,S])=>S.map(s=>{const n=BigInt(s);return {s,off,fail:off.filter(h=>!prime(n+BigInt(h)))}}));
 if(D.some(d=>!d.fail.length))throw Error("uncovered start");
 let cap=Math.max(...D.map(d=>d.fail[0]));
 const full=(1<<D.length)-1;
 const offs=[...new Set(D.flatMap(d=>d.fail))].sort((a,b)=>a-b);
 const cover=offs.map(h=>D.reduce((m,d,i)=>m|((d.fail.includes(h)?1:0)<<i),0));
 let dp=new Map([[0,[]]]);
 for(const [i,h] of offs.entries()){
   for(const [m,v] of [...dp]){
     const z=m|cover[i];if(!dp.has(z)||dp.get(z).length>v.length+1)dp.set(z,[...v,h])
   }
 }
 return {cap, all:D.map(d=>[d.s,d.fail[0],rho(BigInt(d.s)+BigInt(d.fail[0])).toString(),d.fail]), bank:dp.get(full), certifiedPrimes:proven.size}
}
const R=analyze(rows), F=R.all.map(x=>x[3]), bank=[...new Set(F.flat())].sort((a,b)=>a-b);
const covers=S=>F.every(f=>S.some(h=>f.includes(h)));
const pairs=[];
const early=bank.filter(h=>h<=14);
const earlyTriples=[];
for(const a of early)for(const b of early)for(const c of early)
 if(a<b&&b<c&&covers([a,b,c]))earlyTriples.push([a,b,c]);
if(JSON.stringify(earlyTriples)!=="[[2,6,14]]")throw Error("early uniqueness");
for(const a of bank)for(const b of bank)if(a<b&&covers([a,b]))pairs.push([a,b]);
if(bank.some(h=>covers([h])) || JSON.stringify(pairs)!=="[[30,216]]" ||
 R.cap!==14 || !covers([2,6,14]))throw Error("frontier");
console.log(R);
```

## Comparison: the 804/860 full-series placements

The [full-series sweep through starts of 8×10^15](https://github.com/eliottcassidy2000/math/blob/2d7f9010ac7b25e78a9b7a71ee92f36183b0bf38/research/gilbreath-full-series-hulls-804-and-860-excluded-through-eight-quadrillion.md) leaves five starts after the sieve through 997. Its original code reproduces their identities by recording `x` immediately after `surv[1]++`. These five starts have a different frontier: the earliest three-read bank is {0,2,6}, the earliest two-read bank is {6,14}, and the earliest one-read bank is {240}. The complete set of singleton offsets is {240,516,572,600}. At 240 the five respective proper factors (in order below) are 153021601, 1049, 156257, 133277, and 1877. Both {2,6,14} and {30,216} still work when these five starts are added to the eleven above, so the combined frontier is unchanged. These differences concern named terminal reads after each specific sieve, not the sieve cutoff or the underlying prime question.

Append to the replay:

```js
const off=w=>w.reduce((a,x)=>[...a,a.at(-1)+2*x],[0]);
const wide=z=>off([1,2,4,8,61,2,4,8,16,2,4,8,z]).concat(off([1,2,4,8,16,2,4,8,61,2,4,8,z]).map(h=>h+510));
const E=[[55,["4062928096430297","6010117083143267","4646384967627497"]],[27,["2115544916608217","5798714563404857"]]].map(([z,s])=>[wide(z),s]);
function minima(rs,caps){
 const f=rs.all.map(z=>z[3]);const F=(1<<f.length)-1;
 return caps.map(c=>{
  const H=[...new Set(f.flat())].filter(h=>h<=c);
  let D=new Map([[0,0]]);
  for(const h of H){
   const m=f.reduce((a,b,i)=>a|((b.includes(h)?1:0)<<i),0);
   for(const [x,v] of [...D])if((D.get(x|m)??Infinity)>v+1)D.set(x|m,v+1);
  }
  return D.get(F)??null;
 });
}
const W=analyze(E);
const single=W.all[0][3].filter(h=>W.all.every(r=>r[3].includes(h)));
if(JSON.stringify(single)!=="[240,516,572,600]" ||
 JSON.stringify(minima(W,[5,6,13,14,239,240]))!=="[null,3,3,2,2,1]")throw Error("wide");
for(const [i,p] of [153021601n,1049n,156257n,133277n,1877n].entries()){
 const n=BigInt(W.all[i][0])+240n;
 if(n<=p||n%p)throw Error("factor");
}
for(const B of [[0,2,6],[6,14],[30,216],[2,6,14]])
 if(!W.all.every(r=>B.some(h=>r[3].includes(h))))throw Error("bank");
```
