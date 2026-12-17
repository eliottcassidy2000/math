# Nineteen-runner release: what the last numerical inequality actually requires

The [Silver k18-v1.0.0 release](https://github.com/silverdavi/lonely-runner/releases/tag/k18-v1.0.0) reports a proof for nineteen total runners (eighteen moving speeds and a stationary runner). The release describes 102 checked prime gates, geometric upper cap 609.3, and a Lean reduction that takes the lower cases, geometric cap, and prime certifications as inputs. The release also describes separate unconditional Lean companion theorems. This note independently checks the arithmetic reserve in the stated gate list, **not** the geometric bound or gate certificates. Nothing here is a fresh verification of the reported nineteen-runner proof.

Separately, the [sixteen-runner repository correction](https://github.com/munimtechnologies/lonely-runner-16/blob/main/CORRECTION.md) records the October Allikvere deposit (59 gates in its own normalization). The 92-gate number in the [five-half-lap internal calculation](https://github.com/eliottcassidy2000/math/blob/729248b3eabf59c303823e1a88e2280926176cc3/research/lonely-runner-sixteen-five-half-lap-weighted-cover.md) concerns a different cap and route, not priority or the overall frontier.

## Exact omission results for the published list

- With the release's cap **609.3**, **101** gates suffice in the last product contradiction. Exactly **50** choices of omitted gate work: all listed primes at most 397. The next listed prime, 401, costs too much. Even deleting the two smallest primes (31,37) loses too much, so no 100-gate subset suffices under this cap.
- The release reports a scenario maximum of 607.814054 before rounding up the stated bound. **If a uniform strict cap of 607.82 is certified**, **100** of the same gates suffice, and the only pairs that can be omitted are (31,37) and (31,53). Deleting even the three smallest primes loses too much. This is a conditional arithmetic observation, not a claim that the tighter uniform cap has been proved or kernel-checked here.

These counts assume that retained gate proofs do not depend on omitted certificates. Omission is at the level of the final multiplicative contradiction; where a gate is needed to prove another gate, one cannot infer an equal reduction in proof or audit work. This is the same distinction as a name-specific reserve versus an aggregate budget in the [marked fifth-grid erasure calculation](https://github.com/eliottcassidy2000/math/blob/32ebc74272acf3a228439b706f9e4c73df49fcf1/research/lonely-runner-fifth-grid-erasure-margin-curve-and-matching-bank.md).

## Replay

The preregistered divisor is lcm(2,…,19)=232792560, coprime to the listed gates. Reconstruct the list from the release rather than transcribing a printed log total. The scaled logarithm enclosure uses x=(a−b)/(a+b) after reducing a/b to [1,2]. Truncating 2 sum x^(2j+1)/(2j+1) gives the lower estimate; the geometric tail and the integer rounding error supply the upper estimate. All threshold comparisons are integer comparisons, and the optional printed decimals are only for display.

```js
const P=[31,37,53,71,73];
const isPrime=n=>{if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true;};
for(let p=127;p<=733;p++)if(isPrime(p)&&![139,229,233].includes(p))P.push(p);
const S=10n**25n,H=40n;
function slow(a,b){
 const x=a-b,y=a+b;let L=0n;
 if(!x)return [0n,0n];
 for(let j=0n;j<H;j++){const d=2n*j+1n;L+=2n*S*x**d/(d*y**d);}
 const d=2n*H+1n, num=2n*S*x**d*y*y, den=d*y**d*(y*y-x*x);
 return [L,L+H+(num+den-1n)/den];
}
const two=slow(2n,1n);
function log(v){
 let h=0n,b=1n;while(2n*b<=v){b*=2n;h++;}
 const [l,u]=slow(v,b);return [l+h*two[0],u+h*two[1]];
}
const full=P.reduce((x,y)=>x*BigInt(y),232792560n);
const L=log(full), V=new Map(P.map(p=>[p,log(BigInt(p))]));
function enough(set,cap){
 let [a,b]=L;for(const p of set){const [x,y]=V.get(p);a-=y;b-=x;}
 if(a>cap)return true;if(b<=cap)return false;throw Error("precision inadequate");
}
const published=6093n*S/10n, tighter=60782n*S/100n;
const om=P.filter(p=>enough([p],published));
const pairs=P.flatMap((p,i)=>P.slice(i+1).filter(q=>enough([p,q],tighter)).map(q=>[p,q]));
if(P.length!==102||enough(P.slice(0,2),published)||enough(P.slice(0,3),tighter))throw Error("minimal budgets");
if(om.length!==50||om.at(-1)!==397||P.find(p=>!om.includes(p))!==401||
   JSON.stringify(pairs)!=="[[31,37],[31,53]]")throw Error("omission census");
const ids=[[],P.slice(0,1),P.slice(0,2),P.slice(0,3)];
console.log(ids.map(A=>{let [lo,hi]=L;for(const p of A){const [a,b]=V.get(p);lo-=b;hi-=a;}
 return [A,Number(lo)/Number(S),Number(hi)/Number(S)];}));

```
