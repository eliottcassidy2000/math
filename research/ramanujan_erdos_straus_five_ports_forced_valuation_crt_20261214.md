# The same five Erdős–Straus ports certify 93.4111% with finer CRT phases

The [five-port bank](https://github.com/eliottcassidy2000/math/commit/9d7d5c06c6536e7920c8d1c42fc442c971d6532b) covers 77.0058748% of primes p≡1 mod 840 using the first denominators (p+q)/4 for q=11,23,47,59,83. Retain exactly those denominators. Add only small input-residue observations that force extra factor copies, and the certified relative density becomes **326297617407709/349313513472000 = 93.4111063%**. No factorization of an input prime or its five denominators is needed to decide this modular certificate.

## Condition on a common phase

Let L=176400=840·210 and condition on the input phase a modulo L, with a≡1 mod 840. In row q, the congruence (p+q)/4 ≡(a+q)/4 mod L/4 fixes which powers of 2,3,5,7 up to their exponents in L/4 divide the chosen denominator. Mark one factor copy for each forced power. Also condition on p modulo each of 13,17,19,31; at any such auxiliary prime ℓ, the row q gets one additional copy of ℓ if p≡−q mod ℓ. These residue phases are treated jointly across the five rows: a single residue can mark multiple rows or none. We use only nonzero input classes at the auxiliary primes. The five port moduli are distinct and disjoint from the phase moduli.

For each row, use the same exact finite failure automaton as the original bank. Along a multiset of active factor logs, compute the signed quotient mask and the marked input exponent log(4)+sum of logs. Drop a branch once it hits the antipode, or when it fills the entire square subgroup, since a subsequent nonsquare would then guarantee an antipode. A mixed failure must miss both the antipode and the signed side target; the third target is its inverse. Enumerate under the original forced seed, then keep a failure for a finer phase only if its multiset includes **every** newly forced copy (with multiplicity). Identity residues may be ignored. If the finer seed already contains a nonsquare, an all-square factorization is impossible even when p itself is square; otherwise conservatively mark every square input as uncertified. This is the main positive gain from auxiliary primes. A previously certified residue never becomes uncertified.

For a fixed common phase, the five uncertified residue counts multiply by CRT, because the prime port moduli are then independent. Sum those products over the common phases with their exact multiplicities; do **not** multiply any of the unconditional averages. Prime equidistribution in fixed arithmetic progressions converts the count of reduced classes to an asymptotic relative density (see [the original fixed-modulus Siegel–Walfisz paper](https://eudml.org/doc/212643) for the classical input, or the same CRT-to-density step in the five-port bank). This is a finite certified subset, not a claim that every residue outside it fails.

| Extra observations beyond the original bank | Certified relative density |
|---|---:|
| none | 77.0058748% |
| p modulo L only | 85.6091986% |
| then modulo 13 | 89.1852918% |
| then modulo 17 | 91.0126125% |
| then modulo 19 | 92.8209398% |
| then modulo 31 | 93.4111063% |

The final calculation sums 272,160 common-phase patterns (coalescing residues by their five-row marking masks) with multiplicity. It leaves 69,047,688,192,873 uncertified reduced classes out of 1,047,940,540,416,000 in the progression. The same mixed-failure census as the old bank is recovered before using any extra markers: 3, 3, 930, 4,185, 126,352, respectively. So the improvement is a finer filter on the same exact obstruction lists, not more denominators or a sieve estimate applied to incompatible marginals. [Erdős #242](https://www.erdosproblems.com/242) remains open.

## Replay

```js
const ports=[[11,[3],2],[23,[2,3],5],[47,[2,3],5],[59,[3,5],2],[83,[3,7],2]];
const core=[2,3,5,7], A=840*210, aux=[13,17,19,31];
function div(a,q,primes){const N=(a+q)/4, x=[];for(const p of primes){let h=A/4;
 for(let z=p;h%p===0;z*=p,h/=p){if(N%z!==0)break;x.push(p);}
 }return x;}
function pc(x){let s=0;for(;x;x&=x-1n)s++;return s;}
function models(use){
 const types=ports.map(()=>new Map()), phases=[];
 const cats=use.map(p=>[...Array(p-1)].map((_,i)=>i+1).reduce((M,a)=>{
   const mask=ports.reduce((m,q,i)=>m|(+( (a+q[0])%p===0 )<<i),0);
   M.set(mask,(M.get(mask)??0)+1);return M;
 },new Map()));
 function rec(k,bank,n){
   if(k<use.length){for(const [mask,v] of cats[k])rec(k+1,bank.map((a,i)=>mask>>i&1?[...a,use[k]]:a),n*v);return;}
   const rows=bank.map((f,i)=>{const key=f.join(',');const M=types[i];if(!M.has(key))M.set(key,{f,miss:0n,base:0});return M.get(key);});
   phases.push([rows,n]);
 }
 for(let a=1;a<A;a+=840)rec(0,ports.map(p=>div(a,p[0],core)),1);
 const details=[];
 for(let j=0;j<ports.length;j++){
  const [q,seed,g]=ports[j], n=q-1,r=n/2,F=(1n<<BigInt(n))-1n,v=[1];
  for(let i=1;i<n;i++)v.push(v[i-1]*g%q);
  if(new Set(v).size!==n)throw Error("generator");
  const L=new Map(v.map((x,i)=>[x,i]));
  const R=(x,k)=>((x<<BigInt(k))|(x>>BigInt(n-k)))&F,T=(x,a)=>x|R(x,a)|R(x,n-a);
  const H=v.reduce((D,x,i)=>i%2?D:D|(1n<<BigInt(i)),0n);
  const forced=seed.map(x=>L.get(x)), C=new Uint8Array(n);for(const a of forced)C[a]++;
  const all=[...types[j].values()].map(t=>{
   const a=t.f.map(p=>L.get(p%q));if(a.some(x=>x===undefined))throw Error("port divides new prime");
   const B=new Map();for(const b of a)if(b)B.set(b,(B.get(b)??0)+1);
   for(const f of forced)if((B.get(f)??0)<C[f])throw Error("lost base");
   t.base=a.some(x=>x%2)?0:r;return [t,[...B]];
  });
  const miss0=H, anti=1n<<BigInt(r);
  let count=0,total=0;
  function go(D,l,P,mix){
   total++;
   if(D===H||D&anti)return;
   if(mix&&!(D&(1n<<BigInt((P+r)%n)))){
    count++;const bit=1n<<BigInt(P);
    for(const [t,b] of all)if(!(t.miss&bit)&&b.every(([a,h])=>C[a]>=h))t.miss|=bit;
   }
   for(let a=l;a<n;a++){C[a]++;go(T(D,a),a,(P+a)%n,mix||a%2);C[a]--;}
  }
  go(forced.reduce(T,1n),1,(L.get(4)+forced.reduce((a,b)=>a+b,0))%n,0);
  for(const [t] of all)t.n=pc(t.base?t.miss&~miss0:t.miss)+t.base;
  details.push([q,count,total,all.length,[...types[j].values()].map(t=>[t.f.join(','),t.n])]);
 }
 let den=0n,miss=0n;
 for(const [t,h] of phases){miss+=BigInt(h)*t.reduce((z,a)=>z*BigInt(a.n),1n);den+=BigInt(h);}
 return {phase:phases.length,den:String(den*ports.reduce((z,a)=>z*BigInt(a[0]-1),1n)),miss:String(miss),details};
}

function compress(details,use,expand=true){
 const maps=details.map(d=>new Map(d[4]));
 const core=[2,3,5,7],port=[11,23,47,59,83], A=176400;
 const cats=use.map(p=>[...Array(p-1)].map((_,i)=>i+1).reduce((M,a)=>{
   const mask=port.reduce((m,q,i)=>m|(+( (a+q)%p===0 )<<i),0);
   M.set(mask,(M.get(mask)??0)+1);return M;
 },new Map()));
 const div=(a,q)=>{let y=(a+q)/4,f=[];for(const p of core){let h=A/4;for(let z=p;h%p===0;z*=p,h/=p){if(y%z!==0)break;f.push(p);}}return f;};
 let N=0n,D=0n;
 function rec(k,bank,mult){
   if(k<use.length){for(const [mask,h] of cats[k])rec(k+1,bank.map((a,i)=>mask>>i&1?[...a,use[k]]:a),mult*BigInt(h));return;}
   D+=mult;N+=mult*bank.reduce((z,f,i)=>z*BigInt(maps[i].get(f.join(','))),1n);
 }
 if(expand)for(let a=1;a<A;a+=840)rec(0,port.map(q=>div(a,q)),1n);
 else rec(0,[[3],[2,3],[2,3],[3,5],[3,7]],1n);
 const den=D*port.reduce((t,q)=>t*BigInt(q-1),1n);
 function gcd(a,b){return b?gcd(b,a%b):a;}
 const g=gcd(N,den);
 return {N:String(N),D:String(den),f:String((den-N)/g)+"/"+String(den/g),p:(1-Number(N)/Number(den))*100};
}
const z=models([13,17,19,31]);
if(z.miss!=='69047688192873'||z.den!=='1047940540416000'||z.phase!==272160||
  z.details.map(a=>a[1]).join()!=='3,3,930,4185,126352')throw Error('main count');
const sets=[[],[13],[13,17],[13,17,19],[13,17,19,31]];
if(compress(z.details,[],false).f!=='18531741/24065360')throw Error('old count');
const tab=sets.map(a=>compress(z.details,a));
if(tab.map(t=>t.f).join()!==
 '5374477/6277920,1352153977/1516117680,88310931823/97031531520,16211804307323/17465675673600,326297617407709/349313513472000')throw Error('phase bank');
console.log(tab);
```
