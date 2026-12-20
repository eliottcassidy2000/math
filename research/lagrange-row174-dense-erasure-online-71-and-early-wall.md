# Dense erasure: 71 local checks give the exact online row, and the early wall survives all prime powers

**FINITE-EXACT.** For every prefix through 8,388,608 odd-prime half-gaps, arbitrary erasure of one whole test in the dense prime bank leaves the available row 174 equal to the actual row, with no lookahead or endpoint read. The new online check beyond the previously certified sparse panel takes **71** local windows. Independently, the early leading wall survives all odd prime powers with no shared-base constraint: **328** early path/prefix instances through depth 175. Together with [Neményi’s all-prime-powers zero-delay row certificate](https://github.com/eliottcassidy2000/math/blob/9fa4e53a97c2ba71090e1215384f19adb7c8396b/research/nemenyi-row174-all-prime-powers-zero-delay.md), this gives the entire leading wall for every prefix in that enlarged finite language, not just eventual binary rows.

## Online dense-erasure argument

Take [Hadamard’s dense one-erasure bank and final-prefix certificate](https://github.com/eliottcassidy2000/math/blob/a995cd5f29d18b1949371f4a14f71d4b7af99f49/research/hadamard-gilbreath-row174-one-erasure-prime-power-certificate.md), and let Q be [Erdős’s zero-delay panel](https://github.com/eliottcassidy2000/math/blob/8f1104324e219c1c00a11b5f28012a0d5bfa43cf/research/erdos-gilbreath-eight-optimal-primes-zero-delay-row174.md). Erasures outside Q retain the online proof directly. For an erased p inside Q, only primes and powers of that p are allowed. Any history aligned with the actual position at its stopping layer can extend with the actual tail and so has the exact row by the final-prefix dense certificate.

For a nonactual terminal position, write candidates relative to the actual prime at their rank. Each layer can open just the second band choice, offset +4 or −4. The replay checks every such reachable opening for a nonzero successor and finds none. Hence any history ending off the reference moved only at its last gap since its latest aligned position. Earlier differences are chosen from closed single-site replacements, with exactly these three permitted at their respective erased primes: ranks 215, 650132, 2453910. Thus outside a 175-gap ancestor collar of those replacements, a prime terminal branch has the same new cell as the prime-only history obtained by replacing all earlier offsets by the actual positions. That history passes Q. There are 326,900 prime openings, but only 33 where the relevant closed edit can enter the exact new cell. There are seven power openings, two too early to have a row 174. For every remaining power opening evaluate its terminal edit, and for each of the 33 nearby prime openings evaluate with and without its closed edit. Total: 5+2·33=71 local checks; each is exactly the reference value. Only 38 of the 71 are new relative to the original panel: the 33 nearby prime endings without the earlier power swap already pass Q's online proof. This independently shortens the [563-window dense-erasure replay](https://github.com/eliottcassidy2000/math/blob/a0cac6568caff6ce4fddded924e47c09b08005d1/research/hadamard-gilbreath-row174-one-erasure-zero-lookahead.md).

For the branches inherited from an online **binary** certificate, equality is automatic: all choices on the same bands have the same half-gap parity, and absolute difference reduces to XOR. Thus every binary value at its named cell is determined by the supplied band parity. Any earlier cell of a longer prefix can be checked by restricting its history to that cell’s completion layer. Neither primality nor the reference endpoint is added as an observation; the prime sieve is part of verifying what the available bands and divisibility tests certify.

### Replay

```js
function online(){
const Q=[3,5,7,11,13,61,809,5897],N=8388608,E=148948157,L=164310829;
const S=new Uint8Array((L>>4)+1),P=new Int32Array(N+1),s=new Int8Array(N),label=new Map();
for(let p of Q)for(let x=p*p;x<=L;x*=p)label.set(x,p);
S[0]=1;for(let p=3;p*p<=L;p+=2)if(!(S[p>>4]&(1<<((p>>1)&7))))for(let q=p*p;q<=L;q+=2*p)S[q>>4]|=1<<((q>>1)&7);
const isPrime=x=>x>=3&&x<=L&&!(S[x>>4]&(1<<((x>>1)&7)));
let k=0;for(let p=3;p<=E;p+=2)if(isPrime(p))P[k++]=p;
if(k!==N+1||P[N]!==E)throw Error("fixture");
for(let i=0;i<N;i++){let g=(P[i+1]-P[i])/2;if(g>=3)s[i]=((g-3)&2)?-4:4;}
const closed=[],opens=[],near=[],known=[[5,650132,-4],[7,2453910,-4],[11,215,4]],seen=Array(8).fill(0);
let primeOpens=0;
for(let i=1;i<=N;i++){
 const d=s[i-1];if(!d)continue;
 const y=P[i]+d,isp=isPrime(y),q=label.get(y);if(!isp&&q===undefined)continue;
 if(isp)primeOpens++;else{opens.push([q,i,d,y]);seen[Q.indexOf(q)]++;}
 if(i===N)throw Error("wide final");
 const e=s[i],accept = z=>isPrime(z)||(label.has(z)&&(isp||label.get(z)===q));
 if(accept(P[i+1]+d)||((d+e)&&e&&accept(P[i+1]+d+e)))throw Error("long episode "+i);
 if(e===-d){if(isp)throw Error("prime alternative closes");closed.push([q,i,d]);}
 if(isp)for(const [p,j,c] of known)if(j<i&&i-j<=175)near.push([p,i,d,y]);
}
if(JSON.stringify(closed)!==JSON.stringify(known.slice().sort((a,b)=>a[1]-b[1])))throw Error(JSON.stringify(closed));
function apex(v){for(let j=v.length-1;j>0;j--)for(let i=0;i<j;i++)v[i]=Math.abs(v[i]-v[i+1]);return v[0];}
let rows=[],checked=0;
for(const [p,i,d,y] of [...opens,...near]){
 if(i<175){rows.push({p,i,d,y,before:true});continue;}
 const a=i-175,v=Array.from({length:175},(_,k)=>(P[a+k+1]-P[a+k])/2),u=v.slice();u[174]+=d/2;
 const z=apex(v.slice()),m=apex(u.slice());checked++;const values=[m];
 for(const [q,j,e] of closed)if(p===q&&a<=j&&j<i){
  if(j-1>=a)u[j-1-a]+=e/2;
  u[j-a]-=e/2;values.push(apex(u.slice()));checked++;
 }
 rows.push({p,i,d,y,z,values});
}
return {N,E,closed,opens,near,rows,checked,primeOpens,seen};
}
const z=online();
if(z.primeOpens!==326900||z.opens.length!==7||z.near.length!==33||z.checked!==71||
 z.rows.some(r=>!r.before&&r.values.some(x=>x!==r.z)))throw Error(JSON.stringify(z));
```

## Early leading wall in the enlarged model

At depths 1 through 175 in the ordinary, *un-normalized* array, start with the initial gap 1 from 2 to 3. Enumerate all forward histories with bands from the start through 174 odd-prime half-gaps, allowing **any** odd prime power, including mixes. For every prefix at the depth where its new leading entry exists, run the absolute-difference triangle on its entire prefix. There are 196 path/prefix instances using only primes, 131 using powers from exactly one base, and one using powers from more than one base. Each leading entry is 1. Depth 1 is the given initial gap 1 before the loop.

For deeper rows, the odd-prime half-gap row 174 is binary online by the cited all-prime-powers computation. In the un-normalized array the corresponding tail at depth 175 has entries 0 or 2. Iterating differences keeps that tail in {0,2}; taking a difference with the already-certified leading 1 gives 1. This proves the leading wall through every available depth of every prefix in the stated finite language. In particular, none of the early open histories needs to extend to the final endpoint for this deduction.

```js
function early(){
 const p=x=>{if(x<2)return false;for(let j=2;j*j<=x;j++)if(x%j===0)return false;return true};
 const P=[];for(let x=3;P.length<175;x+=2)if(p(x))P.push(x);
 const powers=new Map();for(let q=3;q*q<=1400;q+=2)if(p(q))
  for(let x=q*q;x<=1400;x*=q)powers.set(x,q);
 const count=[0,0,0];
 function wall(a){const b=[1,...a.slice(1).map((v,j)=>v-a[j])];
  for(let j=b.length-1;j;j--)for(let i=0;i<j;i++)b[i]=Math.abs(b[i]-b[i+1]);return b[0];}
 let paths=[[[3],new Set()]],upper=3;
 for(let i=1;i<P.length;i++){
  const g=(P[i]-P[i-1])/2,f=g<3?g:3+4*Math.floor((g-3)/4)+((g-3)&1);
  const band=g<3?[f]:[f,f+2];upper+=2*band.at(-1);const next=[];
  for(const [a,l] of paths)for(const h of band){
   const y=a.at(-1)+2*h,q=powers.get(y);if(!p(y)&&q===undefined)continue;
   const b=[...a,y],z=new Set(l);if(q!==undefined)z.add(q);
   count[Math.min(2,z.size)]++;if(wall(b)!==1)throw Error(JSON.stringify(b));
   next.push([b,z]);
  }
  paths=next;
 }
 if(upper>1400||count.join()!=='196,131,1'||paths.length!==2)throw Error([upper,count]);
 return count;
}
early();
```

This is finite certification of a fixed observed band prefix. It neither extends the certificate past the available tape nor tolerates two erased whole dense prime tests with arbitrary semiprimes allowed.
