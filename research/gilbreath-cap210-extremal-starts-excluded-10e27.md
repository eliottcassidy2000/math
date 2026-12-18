# Cap-210 depth-six extremal starts excluded through 10^27

Extend [Heraclitus's 10^24 certificate](https://github.com/eliottcassidy2000/math/blob/e43c370c9de79c84243b0ec2c33d9c5a55944c86/research/heraclitus-gilbreath-cap210-extremal-starts-excluded-10e24.md). Neither of the two locally admissible 80-gap tapes can have all 81 marked endpoints prime with starting prime ≤10^27. In this height range the upper cap is still 79 gaps, or 73 saturated depth-six windows. No claim is made for starts above that height or for the prime-2 wall.

Use Heraclitus's exact tapes and his prefix CRT, but keep **all** 5,598,720 least residues of the base wheel with primes through 67. Its modulus M is 7858321551080267055879090. Represent a start as r+kM; there are at most 128 possible lift indices k in range. For each additional prime p, precompute a 128-bit mask for each r mod p marking the viable lift indices. Intersect these masks. This checks the lift progression as a whole, not one candidate start at a time. Moreover a forward base residue r gives the reverse base residue −r−15024 mod M, so a second large CRT list is unnecessary. Every full lift mask is empty by p=271 forward and p=211 in reverse. Starts not exceeding those wheel primes already fall under the earlier certificate and its treatment of small primes.

Here is an exact replay:
```js
const X=10n**27n, limit=271, P=[];
const sieve=new Uint8Array(limit+1);
for(let p=2;p<=limit;p++)if(!sieve[p]){
 P.push(p);for(let j=p*p;j<=limit;j+=p)sieve[j]=1;
}
const base=[2,3,5,7,11,13,17,19,23,31,37,29,43,53,41,47,61,67,59];
const tape=[210,210,210], pulses=[60,162,150,174,150,36,174,96,84,126];
pulses.forEach((b,i)=>{tape.push(b,b);if(i<9)tape.push(...Array(6).fill(210));});
tape.push(210,210,210);
const off=[0];for(const g of tape)off.push(off.at(-1)+g);
if(off.length!==81||off.at(-1)!==15024)throw Error('tape');
const banks=[off,off.map(x=>15024-x)].map(Z=>new Map(
 P.map(p=>[p,Uint8Array.from({length:p},(_,r)=>+Z.every(z=>(z+r)%p!==0))])
));
let M=1n,S=[0n];
for(const p of base){
 const mod=BigInt(p), a=Number(M%mod);let inv=1;while(inv*a%p!==1)inv++;
 const good=Array.from(banks[0].get(p)).flatMap((v,r)=>v?[r]:[]),T=[];
 for(const r of S){const s=Number(r%mod);
  for(const u of good)T.push(r+BigInt(((u-s)*inv%p+p)%p)*M);
 }
 M*=mod;S=T;
}
if(M!==7858321551080267055879090n||S.length!==5598720)throw Error('CRT base');
const size=Number(X/M)+1,B=(1n<<BigInt(size))-1n;
if(size!==128)throw Error('lift register');
const rows=banks.map((W,side)=>P.filter(p=>p>67&&p<=(side?211:271)).map(p=>{
 const P=BigInt(p),m=Number(M%P);
 return [P,Array.from({length:p},(_,r)=>{
  let T=0n;for(let k=0;k<size;k++)if(W.get(p)[(r+k*m)%p])T|=1n<<BigInt(k);
  return T;
 })];
}));
const last=[0,0];
for(const z of S)for(let side=0;side<2;side++){
 const r=side?(2n*M-z-15024n)%M:z;
 let v=B;
 for(const [p,T] of rows[side]){
  v&=T[Number(r%p)];if(!v){last[side]=Math.max(last[side],Number(p));break;}
 }
 if(v)throw Error('marked start survives');
}
if(String(last)!=='271,211')throw Error(last);
```
The 128-bit mask deliberately includes some start values larger than 10^27 for some base residues. Since even this larger set is empty after the wheel filters, no final boundary rounding or near-end cutoff is needed.
