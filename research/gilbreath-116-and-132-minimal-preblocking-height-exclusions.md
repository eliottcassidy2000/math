# Shortest three- and four-bit tapes: minimal-wheel exclusions at higher starts

The [span-106 witness](https://github.com/eliottcassidy2000/math/blob/15c4218032f321b151275cad5f56ed1b783d4004/research/gilbreath-actual-consecutive-span-106-optimum.md) appeared only after enlarging the initial preblocking wheel. For the [three span-116 tapes and one span-132 tape](https://github.com/eliottcassidy2000/math/blob/3c6d7f8330dd22ab77e2d6b66594184073de29da/research/gilbreath-all-separations-minimizer-count-and-bridge-subdivision.md), this note computes the initial wheel cutoffs and tests every phase at those cutoffs. A phase is preblocked if the wheel forces every off-tape site composite while none of the designated sites is forced composite.

| Tape | Least wheel prime | Complete-cover phases | Last prime bound | Starts tested | Pass through 997 |
|---|---:|---:|---:|---:|---:|
| 116 A | 41 | 63 | 10²¹ | 207,066,377 | 131,983 |
| 116 B | 41 | 6 | 10²¹ | 19,720,608 | 12,835 |
| 116 C | 41 | 6 | 10²¹ | 19,720,607 | 12,709 |
| 132 A | 47 | 283 | 10²³ | 46,024,504 | 100,841 |

No tuple passes the one-sided strong base-two compositeness test after sieving. The total is 292,532,096 start/tape pairs. This excludes the tested phases only, not all starting phases, nor longer admissible spans. The preceding-wheel completeness checks at 37 and 43 prove the corresponding lower bounds on the least wheel prime. No claim here concerns the leading column of Gilbreath's conjecture.

The verifier uses the [span-106 wheel and progression method](https://github.com/eliottcassidy2000/math/blob/d8049ff7f91b52d9124a0a12ce21170e70b99146/research/littlewood-gilbreath-span106-preblocked-phases-no-prime-tuple-1e18.md) with the actual tape endpoint in place of the fixed 106. Parity covers odd offsets, and the wheel enumeration groups identical cover masks without collapsing distinct residue classes. In every scanned class the first start is above 997; trial division and strong probable-prime rejection therefore certify compositeness even beyond 64-bit sizes.

```js
const P=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47];
const phases=function phases(v,max){
 const U=Array.from({length:1+v.at(-1)/2},(_,i)=>2*i).filter(z=>!v.includes(z));const A=(1n<<BigInt(U.length))-1n;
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


const V=[[0,2,12,48,50,56,60,62,72,92,110,116],[0,6,18,48,50,56,60,66,78,92,110,116],[0,6,18,32,50,56,60,66,78,108,110,116],[0,2,6,18,62,66,68,72,116,128,132]];
const min=[41,41,41,47], prev=[37,37,37,43];
const C=V.map((v,i)=>phases(v,min[i]));
if(C.map(a=>a.R.length).join()!=="63,6,6,283"||V.some((v,i)=>phases(v,prev[i]).R.length))throw Error("phase count");
if(C.some(c=>c.R.some(r=>BigInt(r)<=997n)))throw Error("small start");
const out=V.map((v,i)=>run(i===3?10n**23n:10n**21n,[v],[C[i]])[0]);
if(JSON.stringify(out)!=="[{\"count\":207066377,\"sieved\":131983,\"first\":\"4299812831546201\",\"rem\":[]},{\"count\":19720608,\"sieved\":12835,\"first\":\"2086846203760211\",\"rem\":[]},{\"count\":19720607,\"sieved\":12709,\"first\":\"90183369211358771\",\"rem\":[]},{\"count\":46024504,\"sieved\":100841,\"first\":\"2770661871870382811\",\"rem\":[]}]")throw Error("census");
```
