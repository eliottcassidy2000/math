# Five copies of the original frontier tape can force a genuine four-hole conflict

Answer the wider-spread question from [the 82-placement hypergraph census](riemann-gilbreath-five-roughness-minimal-triple-conflicts.md). No artificial offset board is needed: take five unchanged forward copies of the original A tape (the offset-78 version), with starts
```
0, 53L, 102L, 170L, 191L
```
where L is the product of all primes at most 239 except 71. These windows are disjoint. In each of blocks two through five, name the local missing offset 190. The set of these four actual holes is minimally forbidden: the original marks plus any proper subset are admissible, but adding all four fills the 71-wheel.

At p=71 the start shifts are 0,26,42,70,16. Thus the four named holes land at 3,19,47,64. Those are *exactly* the four classes not occupied by the 235 marks at 71. Each selected hole is private to its class, so any proper subset leaves a class open. At every other prime p≤239, all five starts are 0 mod p, so the residue set of any augmented placement is a subset of A∪{190} modulo p. That one-block augmented tape is admissible, as verified below. At larger primes at most 239 marks and selected holes cannot fill the wheel.

```js
const A=[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292];
const P=Array.from({length:238},(_,i)=>i+2).filter(p=>{for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true});
const L=P.filter(p=>p!==71).reduce((z,p)=>z*BigInt(p),1n);
const starts=[0n,53n,102n,170n,191n].map(k=>k*L),shifts=starts.map(x=>Number(x%71n));
const mark=new Set(shifts.flatMap(u=>A.map(x=>(x+u)%71)));
const missing=Array.from({length:71},(_,i)=>i).filter(i=>!mark.has(i));
const added=shifts.slice(1).map(u=>(190+u)%71);
if(A.includes(190)||P.some(p=>new Set([...A,190].map(x=>x%p)).size===p))throw Error("local hole");
if(String(missing)!=="3,19,47,64"||String(added)!==String(missing))throw Error("71-wheel");
```

The offsets have an intentionally large 97-digit start spread; no minimality claim is made. These are the unchanged width-46 tapes with a new relative placement. No marked site is asserted to be prime, and no actual five-block occurrence follows.
