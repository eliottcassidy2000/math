# Widened cut menus: five four-site banks and a three-site handoff

For the measured finite wall-free Gilbreath panel, extend the [first-nine bundled cut classification](https://github.com/eliottcassidy2000/math/blob/64d2c69fcce66aa7fb1d864566b8496ac2435bbb/research/gilbreath-wall-free-four-cuts-with-larger-wheel.md) to cuts 1 through 12. **Exactly five four-site primality banks work**, and all five need only the wheel through 13. None of them works with the wheel through 11. Their earliest [row-15 handoff](https://github.com/eliottcassidy2000/abstract-structures/blob/f6ad41b412788eca50a446393c1d362bab8612dd/abstract-concepts/gilbreath-wall-free-predicate-lookahead-frontier.md) times with the wheel through 13 are:
```
{3,5,7,8}     21
{4,5,7,8}     26
{3,7,8,10}    26
{3,7,8,11}    32
{8,10,11,12}  20
```

The nineteen prior exact splices already exclude all triples in that menu except {5,10,12}. The replacement below passes full primality at those three cuts, violates an early wall, and rejoins the exact integer diagonal at append 65. Thus three cuts cannot work in the first-twelve menu. Forty-nine four-site candidates survive the original nineteen splices, of which the scan certifies exactly the five above.

Allowing later cuts, [Fermat's three-site bank](https://github.com/eliottcassidy2000/math/blob/00a57990d483ad41915e798535bc6f85b86aa1fc/research/fermat-gilbreath-wall-free-three-primality-cuts.md) {10,19,22} with wheel through 23 also works with the same row-15 handoff: at append 28 there are still three bad-flag states, and at append **29** none. The certified initial source triple and first fifteen wall bounds meet the existing tail verifier's inputs. No measured colors later than row 15 are needed for this composition. This is not a derivation of those colors from primality.

## Replay extension

Load the foundational and extension snippets of the [four-site note](https://github.com/eliottcassidy2000/math/blob/64d2c69fcce66aa7fb1d864566b8496ac2435bbb/research/gilbreath-wall-free-four-cuts-with-larger-wheel.md), then append:
```js
const extendedSubsets=k=>Array.from({length:4096},(_,mask)=>Array.from({length:12},(_,i)=>i+1)
 .filter(i=>mask&(1<<(i-1)))).filter(x=>x.length===k);
const extendedMasks=certificates.map(({edits})=>{
 const a=actual.slice(0,12);for(const [i,u] of edits)if(i<12)a[i]=u;
 let p=3;return a.map(u=>primeReject(p+=2*u));});
const cand=k=>extendedSubsets(k).filter(b=>extendedMasks.every(e=>b.some(i=>e[i-1])));
if(JSON.stringify(cand(3))!=="[[5,10,12]]"||cand(4).length!==49)throw Error("shortlist");
{
 const x=actual.slice(0,65);for(const [i,u] of [[2,18],[4,26],[6,18],[7,35],[8,9],[9,35],[10,18],[12,10],[13,19],[14,19],[16,27],[17,18],[18,17],[19,35],[20,26],[21,35],[22,36],[23,18],[24,9],[25,18],[28,15],[29,10],[30,11],[31,9]])x[i]=u;
 let a=[],d=[],p=3,bad=false;
 for(let n=1;n<=65;n++){
  const u=x[n-1];p+=2*u;
  if(u<1||u>36||([5,10,12].includes(n)&&primeReject(p)))throw Error("splice prime");
  a=step(a,actual[n-1]);d=step(d,u);
  if(d.some((u,i)=>(i===0||n!==i+1)&&(u-a[i])%8))throw Error("splice color");
  bad||=d.at(-1)>1;
 }
 if(!bad||d.some((u,i)=>u!==a[i]))throw Error("splice rejoin");
}
const exact=[[3,5,7,8],[4,5,7,8],[3,7,8,10],[3,7,8,11],[8,10,11,12]];
const ordered=x=>x.map(b=>b.join()).sort().join(";");
for(const test of [primeReject,test13])
 if(ordered(cand(4).filter(b=>!exactScan(65,b,test)))!==ordered(exact))throw Error("wider classification");
if(exact.some(b=>!exactScan(65,b,wheel([3,5,7,11]))))throw Error("smaller wheel");
for(const [b,k] of exact.map((b,i)=>[b,[21,26,26,32,20][i]]))
 if(!scan15(k-1,b,test13)||scan15(k,b,test13))throw Error("wide handoff");
const test23=wheel([3,5,7,11,13,17,19,23]), three=[10,19,22];
if(!scan15(28,three,test23)||scan15(29,three,test23))throw Error("three-site handoff");
```
