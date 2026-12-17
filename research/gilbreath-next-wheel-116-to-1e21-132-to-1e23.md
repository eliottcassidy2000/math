# The Gilbreath next wheels for spans 116 and 132

The [span-106 witness](https://github.com/eliottcassidy2000/math/blob/15c4218032f321b151275cad5f56ed1b783d4004/research/gilbreath-actual-consecutive-span-106-optimum.md) first appeared one prime beyond the initial complete wheel of its tape. Testing that same step for the four shortest higher-precision tapes gives **no span-116 witness fully preblocked through 43 at endpoint at most 10^21, and no span-132 witness fully preblocked through 53 at endpoint at most 10^23**.

This extends [Gauss's next-wheel scan](https://github.com/eliottcassidy2000/math/blob/d71079102171d4544e5b6e946a94c7cf9c08981b/research/gauss-gilbreath-full-preblocking-phases-116-132-168.md). The first-cutoff phases were [checked to the same endpoint limits](https://github.com/eliottcassidy2000/math/blob/3ae8d42021910129d506b6a40d188e3f6d4324d8/research/gilbreath-116-and-132-minimal-preblocking-height-exclusions.md). The table checks only new phases, those whose projection to the old primorial was not already a full cover.

| Tape span | Old phases | New phases | Endpoint | New start/tape pairs | Pass division through 997 | Pass all base-two strong tests |
|---:|---:|---:|---:|---:|---:|---:|
| 116 | 63 | 3506 | 10^21 | 267986236 | 237768 | 0 |
| 116 | 6 | 2266 | 10^21 | 173205034 | 153766 | 0 |
| 116 | 6 | 1059 | 10^21 | 80946201 | 71722 | 0 |
| 132 | 283 | 51216 | 10^23 | 157156605 | 431720 | 0 |

The tape list is from the [all-separation span classification](https://github.com/eliottcassidy2000/math/blob/3c6d7f8330dd22ab77e2d6b66594184073de29da/research/gilbreath-all-separations-minimizer-count-and-bridge-subdivision.md). Omitted even positions can still be composite with prime divisors beyond the named wheel cutoff, so this is not an all-phase exclusion. The base-two test is used only to reject composites, not to certify primes or occurrences.

## Exact JavaScript replay

Adapted from the [variable-residue cover and span-106 sieve](https://github.com/eliottcassidy2000/math/blob/d8049ff7f91b52d9124a0a12ce21170e70b99146/research/littlewood-gilbreath-span106-preblocked-phases-no-prime-tuple-1e18.md). Equal coverage masks retain all their CRT labels.

```js
const V=[[0,2,12,48,50,56,60,62,72,92,110,116],[0,6,18,48,50,56,60,66,78,92,110,116],[0,6,18,32,50,56,60,66,78,108,110,116],[0,2,6,18,62,66,68,72,116,128,132]];
const P=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53];
const phases=function phases(v,max){
 const U=Array.from({length:(v.at(-1)/2+1)},(_,i)=>2*i).filter(z=>!v.includes(z));const A=(1n<<BigInt(U.length))-1n;
 const B=P.filter(p=>p<=max).map(p=>{const M=new Map();for(let r=0;r<p;r++)if(v.every(z=>(z+r)%p)){const w=U.reduce((m,x,i)=>m|((x+r)%p?0n:1n<<BigInt(i)),0n),y=M.get(w)??[];y.push(BigInt(r));M.set(w,y);}return [BigInt(p),[...M]];});
 const T=Array(B.length+1).fill(0n),mem=B.map(()=>new Map()),out=[];
 for(let i=B.length-1;i>=0;i--)T[i]=B[i][1].reduce((m,z)=>m|z[0],T[i+1]);
 function exists(i,K){if(!K)return true;if(K&~T[i])return false;if(mem[i].has(K))return mem[i].get(K);const r=B[i][1].some(([m,v])=>exists(i+1,K&~m));mem[i].set(K,r);return r;}
 let Mod=1n;for(const [p] of B)Mod*=p;
 function go(i,M,r,K){if(!exists(i,K))return;if(i===B.length){out.push(r.toString());return;}const [p,o]=B[i];let k=1n;while(M*k%p!==1n)k++;for(const [m,a]of o)if(exists(i+1,K&~m))for(const t of a)go(i+1,M*p,r+M*((((t-r)%p+p)*k)%p),K&~m);}
 go(0,1n,0n,A);return {m:Mod.toString(),R:out};
};
const run=(X,V,R)=>{
 const P=[];for(let p=2;p<=997;p++)if(P.every(q=>q*q>p||p%q))P.push(p);
 function strong(n,a){let d=n-1n,s=0;while(!(d&1n)){d>>=1n;s++;}let y=1n;for(;d;d>>=1n,a=a*a%n)if(d&1n)y=y*a%n;
 if(y===1n||y===n-1n)return true;while(--s>0){y=y*y%n;if(y===n-1n)return true;}return false;}
 return V.map((v,j)=>{
 const M=BigInt(R[j].m),phases=R[j].R.map(BigInt),Ptest=P.filter(p=>M%BigInt(p));
 const W=Ptest.map(p=>{let k=1;const m=Number(M%BigInt(p));while(m*k%p!==1)k++;return [p,k,[...new Set(v.map(z=>(p-z%p)%p))]];});
 let count=0,sieved=0,first=null;const rem=[];
 for(const r of phases){const n=Number((X-BigInt(v.at(-1))-r)/M)+1;if(n<=0)continue;count+=n;const F=new Uint8Array(n);
 for(const [p,k,Z] of W){const h=Number(r%BigInt(p));for(const z of Z)for(let i=(z-h+p)*k%p;i<n;i+=p)F[i]=1;}
 for(let i=0;i<n;i++)if(!F[i]){sieved++;const s=r+BigInt(i)*M;first=first===null||s<first?s:first;
 if(v.every(z=>strong(s+BigInt(z),2n)))rem.push(String(s));}}
 return {count,sieved,first:first===null?null:String(first),rem};
 });
};
const expected=[{"count":267986236,"sieved":237768,"first":"7848889769612861","rem":[]},{"count":173205034,"sieved":153766,"first":"17444308355315861","rem":[]},{"count":80946201,"sieved":71722,"first":"17484002188546241","rem":[]},{"count":157156605,"sieved":431720,"first":"152475434443432421","rem":[]}];
for(let i=0;i<V.length;i++){
  const v=V[i], old=phases(v,i===3?47:41), r=phases(v,i===3?53:43);
  const prev=new Set(old.R), M=BigInt(old.m);
  r.R=r.R.filter(x=>!prev.has(String(BigInt(x)%M)));
  if(old.R.length!==[63,6,6,283][i]||r.R.length!==[3506,2266,1059,51216][i])
    throw Error("phase count");
  const o=run(10n**BigInt(i===3?23:21),[v],[r])[0];
  if(JSON.stringify(o)!==JSON.stringify(expected[i]))throw Error("sieve");
}
```
