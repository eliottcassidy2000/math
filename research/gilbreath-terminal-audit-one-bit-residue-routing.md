# One named bit selects the rejecting site: modulus 43, threshold 167, character 1669

**FINITE-EXACT.** The [combined terminal-frontier audit](https://github.com/eliottcassidy2000/math/blob/4ece5c37bfcf16992fc00b3f6a3869da59ca3e92/research/gilbreath-two-free-tail-cores-optimal-terminal-offset-frontier.md) has 16 marked rows after their published sieves. Its unique two-address bank is {30,216}. Can a single bit computed from the start pick the correct address, without keeping a core or sweep label? Yes. The least modulus for an arbitrary residue bit is **43**, for a single threshold it is **167** (over all integer moduli), and for a Legendre-symbol bit it is **1669** (over odd primes, allowing either assignment of zero). The bit itself is an extra computation; each row then needs one expensive terminal test. Neither the incoming sieve nor the conjecture is changed.

| Bit | Choose offset 30 when | Otherwise |
|---|---|---|
| Lookup modulo 43 | residue belongs to {4,7,16,18,32,36} | 216 |
| Threshold modulo 167 | least nonnegative residue is at least 56 | 216 |
| Quadratic character modulo 1669 | start is a nonzero square modulo 1669 | 216 |

The [core-label cost audit](https://github.com/eliottcassidy2000/math/blob/2e629d6b561b68fbc782453cc7bb7c65a76e1915/research/gilbreath-five-sweeps-class-label-and-total-terminal-probe-frontier.md) gives more natural labels different prices on its larger input. Here we use the [fixed-short ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/README.md) in the opposite direction: test which arithmetic quotients can carry a useful replacement mark.

## A complete obstruction for every modulus

Six starts can only use 30 among the pair, five can only use 216, and five can use either. Let A and B be the first two sets. Two addresses are forced by the previous audit, so a bit modulo m works **iff** it separates the reductions of A and B. Equivalently m divides none of the 30 positive cross-differences |a−b|. Thus moduli 47, 53, 89 and 101 fail after 43 succeeds: success is not monotone in the modulus. Among prime moduli, the blacklist is the 68 distinct prime divisors of those differences. The threshold and character have stronger conditions: ordered residue separation, and opposite constant quadratic signs, respectively. Case-checking each smaller modulus with the exact tests below proves sharpness. This uses base-2 failure for rejection; on these 16 rows the exact-primality masks in the combined audit agree with the base-2 masks.

```js
const O=[[0,2,6,14,30,62,66,74,90,212,216,224,480,482,486,494,510,632,636,644,660,692,696,704],[0,2,6,14,30,152,156,164,180,212,216,224,510,512,516,524,540,572,576,584,600,722,726,734],[0,2,6,14,30,152,156,164,180,212,216,224,240,350,510,512,516,524,540,572,576,584,600,722,726,734,750,860],[0,2,6,14,30,152,156,164,180,212,216,224,240,294,510,512,516,524,540,572,576,584,600,722,726,734,750,804]];
const S=[["916958836459577",0],["768803923863887",0],["916303659667307",0],["450909556756427",0],["665088198507827",1],["40981089762707",1],["740937599535227",1],["303392822425787",1],["642987281960117",1],["699778805709077",1],["163228539106727",1],["4062928096430297",2],["6010117083143267",2],["4646384967627497",2],["2115544916608217",3],["5798714563404857",3]];
function pow(a,e,n){let s=1n;for(;e;e>>=1n,a=a*a%n)if(e&1n)s=s*a%n;return s}
function sprp(n,a){if(n===2n)return true;if(n<2n||!(n&1n))return false;
 let d=n-1n;while(!(d&1n))d>>=1n;
 let x=pow(a,d,n);if(x===1n)return true;
 for(;d<n-1n;d<<=1n,x=x*x%n)if(x===n-1n)return true;
 return false
}
const R=S.map(([s,i])=>({s:BigInt(s),bad:O[i].filter(h=>!sprp(BigInt(s)+BigInt(h),2n))}));
const a=R.filter(r=>!r.bad.includes(216)).map(r=>r.s);
const b=R.filter(r=>!r.bad.includes(30)).map(r=>r.s);
if(a.length!==6||b.length!==5||R.some(r=>!r.bad.includes(30)&&!r.bad.includes(216)))throw Error("rows");
const D=a.flatMap(x=>b.map(y=>x>y?x-y:y-x));
const res=(L,m)=>L.map(x=>Number(x%BigInt(m)));
const isPrime=p=>p>1&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d);
const group=(m)=>D.every(d=>d%BigInt(m)!==0n);
const cut=m=>Math.max(...res(a,m))<Math.min(...res(b,m))||Math.max(...res(b,m))<Math.min(...res(a,m));
function character(p){
 const v=x=>Number(pow(BigInt(x),BigInt((p-1)/2),BigInt(p)));
 return [false,true].some(z=>[false,true].some(sign=>{
  const bit=x=>x===0?z:v(x)===1;
  return res(a,p).every(x=>bit(x)===sign)&&res(b,p).every(x=>bit(x)!==sign);
 }));
}
const least=(f,B)=>Array.from({length:B-1},(_,i)=>i+2).find(f);
if(least(group,43)!==43||least(cut,167)!==167||
 least(p=>p>2&&isPrime(p)&&character(p),1669)!==1669)throw Error("minimum");
const banned=[2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n,41n,47n,53n,89n,101n,107n,113n,173n,179n,211n,227n,233n,241n,293n,431n,463n,593n,613n,821n,883n,1489n,2647n,3359n,3769n,7883n,8101n,8779n,10837n,74747n,112139n,135301n,220513n,649151n,657529n,851351n,988859n,1522811n,9384259n,11279087n,13815937n,19436479n,24349891n,31136627n,48949921n,80446099n,132415133n,148861463n,312509969n,557064779n,2138849873n,3210428017n,3534301019n,5966999851n,14601196403n,87254119867n,135059776037n];
if(!banned.every((p,i)=>D.some(d=>d%p===0n)&&(!i||p>banned[i-1])))throw Error("banned");
for(const p of banned)for(let d=2n;d*d<=p;d++)if(p%d===0n)throw Error("not prime");
for(let d of D){for(const p of banned)while(d%p===0n)d/=p;if(d!==1n)throw Error("factorization")}
const calc=a.map(n=>Number(n%43n)).sort((i,j)=>i-j);
if(JSON.stringify(calc)!=="[4,7,16,18,32,36]")throw Error("calibration");
```
