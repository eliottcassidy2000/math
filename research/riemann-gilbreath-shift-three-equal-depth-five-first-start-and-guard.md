# The equal-height shift-three word: first occurrence and two exact guard costs

The unique depth-five equal-height word under gap cap 14 and at most two gaps above eight is (2,3,1,5,4,3,3,2,7). [Erdős's prime certificate](https://github.com/eliottcassidy2000/math/blob/7d5020d875449b9d877f722c05e2b7140a276a1d/research/erdos-gilbreath-shift-three-forced-stencil-bounded-first-hit-maxima.md) gives a realization at 39,467,229,817. A separate exact wheel scan confirms this is the **first positive start**. Three earlier starts make all ten marked values prime but each has at least one interloper prime.

The exact minimum wheel when the starting residue is free is **9,699,690**, attained by start 6,848,857 modulo that modulus. If the guard has to contain the first actual prime block, the minimum rises to **244,288,734,690**, using (2,3,5,7,11,13,17,151,3169). A free guard class is not a prime realization. Conversely these guard costs concern forcing every interloper by fixed divisibility, not the next occurrence of the ten-prime word.

All offsets are measured from the start. The required offsets are 0,4,10,12,22,30,36,42,46,60. A guard modulus contains 2, forcing the omitted odd offsets composite. For the even interlopers, every selected odd prime chooses one residue class avoiding all required offsets; its bitmask is the subset of interlopers it forces. CRT combines those choices independently. The free search chooses an uncovered offset and branches over guards for it, pruning at the current modulus upper bound. Memoization may use the product and covered mask: distinct prime factors cannot be reused, and all unused residue choices are independent. A prime >60 covers at most one offset and misses every required offset whenever it covers an interloper. There are only 21 interlopers, so such guards can be replaced by the smallest distinct primes >60; the replay cutoff 200 is more than sufficient.

When the start is fixed, a prime's residue no longer varies. Factor the 21 interlopers, enumerate all prime choices at most 60, and fill each uncovered offset by its least available divisor >60. Such a divisor cannot serve two different offsets, so that last step is exactly optimal.

The first-occurrence replay enumerates all live starts up to the witness by CRT through 19 (880 residue classes), then checks primes through 997. For starts ≤997 trial division is used separately so equality with a wheel prime cannot cause a false veto. The modular tests on the remaining starts are compositeness screens only: every claimed prime is checked by trial division.

## Replays

```js

const O=[0,4,10,12,22,30,36,42,46,60], J=Array.from({length:30},(_,i)=>2*i).filter(x=>!O.includes(x)), full=(1<<J.length)-1;let best=9699691,witness=[],calls=0;
const options=J.map(()=>[]);
for(let p=3;p<=200;p+=2){let ok=true;for(let d=3;d*d<=p;d+=2)if(p%d===0){ok=false;break}if(!ok)continue;
 const residues=[...new Set(J.map(x=>(p-x%p)%p))];
 for(let r of residues){if(O.some(x=>(r+x)%p===0))continue;
   let mask=0;for(let i=0;i<J.length;i++)if((r+J[i])%p===0)mask|=1<<i;
   for(let i=0;i<J.length;i++)if(mask>>i&1)options[i].push([p,r,mask]);
 }}
const seen=new Set();
function go(M,mask,chain){if(mask===full){if(M<best){best=M;witness=chain;}return;}
 if(seen.has(M+":"+mask))return;seen.add(M+":"+mask);calls++;
 let P;
 for(let i=0;i<J.length;i++)if(!(mask>>i&1)){
   const V=[];for(let o of options[i]){if(o[0]*M>=best)break;if(M%o[0])V.push(o);}
   if(!P||V.length<P.length)P=V;if(!P.length)return;
 }
 for(let [p,r,m] of P)go(p*M,m|mask,chain.concat([[p,r]]));
}
go(2,0,[]);let r=1;while(r<best&&!witness.every(([p,s])=>r%p===s))r+=2;
console.log({best,r,witness,calls});

```
```js

const O=[0,4,10,12,22,30,36,42,46,60],J=Array.from({length:30},(_,i)=>2*i).filter(x=>!O.includes(x)),s=39467229817,full=(1<<J.length)-1;
let map=new Map(),large=J.map(()=>Infinity);
for(let i=0;i<J.length;i++){let n=s+J[i];const add=p=>{if(p>60)large[i]=Math.min(large[i],p);else map.set(p,(map.get(p)||0)|(1<<i));};
for(let d=3;d*d<=n;d+=2)if(n%d===0){add(d);while(n%d===0)n/=d;}if(n>1)add(n);}
const Q=[...map];let best=1n<<1024n, result;
for(let m=0;m<(1<<Q.length);m++){
 let B=2n, covered=0,chosen=[2];
 for(let i=0;i<Q.length;i++)if((m>>i)&1){let [p,v]=Q[i];B*=BigInt(p);covered|=v;chosen.push(p);}
 for(let i=0;i<J.length;i++)if(!((covered>>i)&1)){if(!Number.isFinite(large[i])){B=best;break}B*=BigInt(large[i]);chosen.push(large[i]);}
 if(B<best){best=B;result=chosen;}
}
console.log({best:best.toString(),result});

```
```js

const O=[0,4,10,12,22,30,36,42,46,60];
const J=Array.from({length:30},(_,i)=>2*i).filter(x=>!O.includes(x));
const plist=[];for(let p=2;p<=997;p++)if(plist.every(q=>p%q))plist.push(p);
let B=1,V=[0];
function masks(p,S){const A=new Uint8Array(p).fill(1);for(let o of S)A[(p-o%p)%p]=0;return A}
for(const p of plist.slice(0,8)){const A=masks(p,O),R=[];for(let r of V)for(let i=0;i<p;i++){let x=r+B*i;if(A[x%p])R.push(x)}V=R;B*=p;}
V.sort((a,b)=>a-b);
const f=plist.slice(8).map(p=>[p,masks(p,O)]);
function prob(x){let n=BigInt(x),d=n-1n,s=0;while(!(d&1n)){d>>=1n;s++;}
 for(let p of [2n,3n,5n,7n]){let v=1n,k=d;for(;k;k>>=1n,p=p*p%n)if(k&1n)v=v*p%n;if(v===1n||v===n-1n)continue;
 let i=1;for(;i<s;i++){v=v*v%n;if(v===n-1n)break}if(i===s)return false;}return true;}
const div=x=>{for(let i=3;i*i<=x;i+=2)if(x%i===0)return i;return 0};
let hits=0,last=0,result=null;
outer: for(let b=0;b<=39467229817;b+=B)for(let r of V){let p=b+r;if(p<=997||p>39467229817)continue;
 if(f.some(([q,A])=>!A[p%q]))continue;if(!O.every(o=>prob(p+o)))continue;
 if(O.some(o=>div(p+o)))continue;hits++;let ds=J.map(o=>div(p+o));if(ds.every(Boolean)){result={p,O,J,ds};break outer}last=p;
}
for(let p=3;p<=997;p+=2){if(O.every(o=>!div(p+o))&&J.every(o=>div(p+o)))throw Error("earlier small start");} console.log({B,n:V.length,hits,last,result});

```
