# The 47-wheel span-116 search through 10^20

All three 3-bit span-116 tapes have been tested at **every** phase in which the wheel through 47 preblocks every unmarked site, through final prime 10^20. None succeeds. This extends the [wheel-43 search through 10^19](https://github.com/eliottcassidy2000/math/blob/d71079102171d4544e5b6e946a94c7cf9c08981b/research/gauss-gilbreath-full-preblocking-phases-116-132-168.md). The calculation does not exclude phases needing larger guard primes, and does not establish the global actual minimum.

| Tape | 47-wheel phases | Least positive phase | Candidate starts | Survive trial sieve through 997 | All 12 marks pass |
|---|---:|---:|---:|---:|---:|
| 1 | 518,295 | 247,091,116,451 | 84,290,701 | 100,035 | 0 |
| 2 | 326,328 | 1,659,399,093,371 | 53,070,927 | 63,338 | 0 |
| 3 | 218,311 | 1,383,407,729,051 | 35,504,104 | 42,320 | 0 |

The modulus is 614889782588491410. In total this is 1,062,934 tape/phase pairs and 172,865,732 tape/start pairs. The 43-wheel phases account for exactly 320,670 of them at the phase level: every previously preblocked phase has 35 eligible lifts modulo 47, since the 12 marked residues there are distinct. Thus 742,264 phase pairs are new. The farthest base-2 screen progress was tape 2, with two starts passing its first nine marks before failing the tenth.

A useful wheel check: all three tapes have **identical singular-series tails beyond 47**. A collision of two even offsets modulo an odd prime requires their difference to be at least twice that prime. For primes over 58 this is impossible, and the two additional primes 53 and 59 are directly checked below (59 is already automatic). So, under fixed-progression prime-tuple asymptotics, eligible phases throughout these tapes have the same leading marked-prime density per unit progression index. This is conditional, and is not needed for the finite exclusion.

### Replay

The disjoint first-cover branching and progression-index trial sieve below follow the linked 43-wheel replay. Membership in each CRT phase guarantees the omitted odd sites are composite for starts above 47 (even sites are automatic); all sampled phase starts exceed 997. Failure of the strong base-2 test disproves primality, so no positive certification is assumed.

```js
function count(limit,S=[0,1,3,25,31,39,43,45,46,48,54,76,84]){
const U=Array.from({length:Math.max(...S)+1},(_,i)=>i).filter(i=>!S.includes(i));
const P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67].filter(x=>x<=limit);
const bits=U.map((_,i)=>1n<<BigInt(i)),pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
const V=P.map(p=>Array.from({length:p},(_,r)=>r).filter(r=>!S.some(x=>x%p===r))
 .map(r=>({r,m:U.reduce((m,x,i)=>m|(x%p===r?bits[i]:0n),0n)})));
const D=V.map(v=>(1n<<BigInt(v.length))-1n);
const I=U.map((h,i)=>V.flatMap((v,j)=>v.flatMap((x,k)=>x.m&bits[i]?[[j,k,1n<<BigInt(k)]]:[])));
let calls=0, leaves=0;const example=[];
function sample(D,i=0,n=1n,M=2n){if(i===P.length){example.push(n);return;}const p=BigInt(P[i]);for(let k=0;k<V[i].length;k++)if(D[i]>>BigInt(k)&1n){const r=(p-2n*BigInt(V[i][k].r)%p)%p;let t=0n;while((n+t*M)%p!==r)t++;sample(D,i+1,n+t*M,M*p);}}
function go(R,D){
 calls++;
 if(!R){leaves++;sample(D);return D.reduce((n,d)=>n*BigInt(pop(d)),1n);}
 if(D.some(d=>d===0n))return 0n;
 let cap=0;
 for(let j=0;j<P.length;j++){let t=0;for(let k=0;k<V[j].length;k++)if(D[j]>>BigInt(k)&1n)t=Math.max(t,pop(V[j][k].m&R));cap+=t;}
 if(cap<pop(R))return 0n;
 let w=null;
 for(let i=0;i<U.length;i++)if(R&bits[i]){
  const z=I[i].filter(([j,k,b])=>D[j]&b);
  if(!z.length)return 0n;
  if(!w||z.length<w.length)w=z;
  if(w.length===1)break;
 }
 w.sort(([j,k],[l,h])=>pop(V[l][h].m&R)-pop(V[j][k].m&R));
 let n=0n;
 const E=D.slice();
 for(const [j,k,b] of w){
  const F=E.slice();F[j]=b;
  n+=go(R&~V[j][k].m,F);
  E[j]&=~b;
  if(!E[j])break;
 }
 return n;
}
const n=go((1n<<BigInt(U.length))-1n,D);
return [limit,n.toString(),D.reduce((a,b)=>a*BigInt(pop(b)),1n).toString(),calls,leaves,example.sort((a,b)=>a<b?-1:a>b?1:0).map(String)];
}
function scan(P,M,phases,cap){
 const primes=[];for(let p=3;p<=997;p+=2)if(primes.every(j=>j*j>p||p%j))primes.push(p);
 const inv=(a,p)=>{let r=1;for(let i=0;i<p-2;i++)r=r*a%p;return r};
 const wheel=primes.filter(p=>M%BigInt(p)!==0n).map(p=>{let invm=inv(Number(M%BigInt(p)),p);return [p,BigInt(p),invm,P.map(d=>(p-d*invm%p)%p)]});
 const strong=n=>{let d=n-1n,s=0;while(!(d&1n)){d>>=1n;s++;}let x=1n,b=2n;for(let e=d;e;e>>=1n){if(e&1n)x=x*b%n;b=b*b%n;}if(x===1n||x===n-1n)return true;for(let j=1;j<s;j++){x=x*x%n;if(x===n-1n)return true;}return false;};
 const hit=[], raw=Array(P.length+1).fill(0);let candidates=0,survivors=0;
 for(const av of phases){const a=BigInt(av);if(a+BigInt(P.at(-1))>cap)continue;
 const L=Number((cap-BigInt(P.at(-1))-a)/M)+1,A=new Uint8Array(L);candidates+=L;
 for(const[p,b,inv,W]of wheel){const x=(p-Number(a%b)*inv%p)%p;for(const w of W)for(let j=(w+x)%p;j<L;j+=p)A[j]=1;}
 for(let j=0;j<L;j++)if(!A[j]){survivors++;const n=a+M*BigInt(j);let i=0;for(;i<P.length;i++)if(!strong(n+BigInt(P[i])))break;raw[i]++;if(i===P.length)hit.push(String(n));}
 }return {candidates,survivors,raw,hit};
}

const Q=[[0,2,12,48,50,56,60,62,72,92,110,116],[0,6,18,48,50,56,60,66,78,92,110,116],[0,6,18,32,50,56,60,66,78,108,110,116]];
const M=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47].reduce((a,p)=>a*BigInt(p),1n);
const want=[[518295,84290701,100035,247091116451],[326328,53070927,63338,1659399093371],[218311,35504104,42320,1383407729051]];
for(let i=0;i<Q.length;i++){
 const A=Q[i],d=count(47,A.map(x=>x/2)),r=scan(A,M,d[5],10n**20n);
 if([Number(d[1]),r.candidates,r.survivors,Number(d[5][0])].join()!==want[i].join()||r.hit.length)throw Error(i);
 for(const p of [47,53,59])if(new Set(A.map(x=>x%p)).size!==12)throw Error("residue tail");
}
```
