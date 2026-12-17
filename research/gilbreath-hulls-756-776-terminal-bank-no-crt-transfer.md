# A finite terminal bank is not a periodic sieve compression

[Noether's two-hull calculation](https://github.com/eliottcassidy2000/math/blob/cc76724a078c2d55d614538c71dc278d4ce82ec0/research/gilbreath-756-776-sharp-post199-shared-composite-offset-bank.md) covers the 789 tagged starts through 10^15 with a bank of 19 addresses after its full sieve through 199. If it must agree with the full sieve through 739 on *all CRT phases*, 19 jumps to **30**: all 28 addresses are individually necessary per hull, and their union has size 30.

Indeed, modulo 211 the 28 wanted offsets are all distinct on either hull. For any omitted address t, set the start to −t mod 211. At every other late prime choose a residue avoiding every wanted site (there are fewer sites than residues); through 199 choose any joint wheel survivor. CRT gives a progression of starts, with arbitrarily large positive representatives, where the full late sieve rejects at exactly the one wanted offset t and the shortened bank accepts. Adding a finite set of further divisor primes does not remove these witness progressions, since each larger prime can likewise be avoided at every wanted site. This concerns divisibility tests, not primality or the first failure of the Gilbreath fold.

On the already-sieved phase space the exact conditional fraction surviving a bank B is product over primes 211–739 of (1−|B mod p|/p), with B restricted to the required sites on that hull. The published 19-address common bank therefore accepts about **8.70211×** and **6.98279×** as many periodic phases as the full late sieve on hulls 756 and 776 respectively. This is an unbounded exact phase count, not a contradiction to the bounded survivor audit.

```js
const H=[[0,2,6,14,30,152,156,164,180,212,216,224,240,246,510,512,516,524,540,572,576,584,600,722,726,734,750,756],[0,2,6,14,30,152,156,164,180,212,216,224,240,266,510,512,516,524,540,572,576,584,600,722,726,734,750,776]];

const common=[0,6,14,30,152,180,212,224,266,516,524,540,572,576,584,600,722,734,750];
const prime=p=>p>1&&!Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,i)=>i+2).some(q=>p%q===0);
const P=Array.from({length:739},(_,i)=>i+1).filter(prime);
const d=(T,p)=>new Set(T.map(t=>t%p)).size;
const num=(T,f)=>P.filter(p=>p>199).reduce((a,p)=>a*BigInt(p-d(T.filter(f),p)),1n);
if(new Set(H.flat()).size!==30||H.some(T=>d(T,211)!==28||P.some(p=>p<=199&&d(T,p)>=p)))throw Error("CRT");
const bounds=[[8702110n,8702111n],[6982786n,6982787n]];
H.forEach((T,i)=>{const a=num(T,t=>common.includes(t)),b=num(T,()=>true),[lo,hi]=bounds[i];if(!(lo*b<1000000n*a&&1000000n*a<hi*b))throw Error('ratio');});
```
