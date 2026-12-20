# Three ternary apex residues share one actual prime key at global span 64

**Exact.** At depth eight the globally minimum span for three consecutive-prime windows sharing the complete mod-9 prime word and lower ledgers, but realizing all three possible apex residues modulo 9, is **64**. The three actual integer apices are already **0, 3, 6**. This attains [Cauchy's admissible lower bound](https://github.com/eliottcassidy2000/math/blob/c83e3908fc453b44140a3fbdace32a7a754a416f/research/cauchy-gilbreath-first-ternary-full-trit-shape-fiber.md), which excludes smaller spans even before requiring consecutive primality.

| Start | All offsets of primes in its closed span-64 interval | L | S0 | S1 | Apex |
|---:|---|---:|---:|---:|---:|
| 18013993159 | 0, 4, 24, 28, 30, 40, 42, 54, 60, 64 | 362 | -112 | -23 | 0 |
| 45926051179 | 0, 22, 24, 28, 30, 40, 42, 54, 60, 64 | 443 | -193 | -9 | 3 |
| 12174584287 | 0, 4, 6, 10, 12, 40, 42, 54, 60, 64 | 1064 | -634 | 35 | 6 |

The common pointwise residues are (4,8,1,5,7,8,1,4,1,5), and (L mod 9, S0 mod 9)=(2,5). The triple realizes an entire **output** residue fiber. It does *not* realize all three values of just one fold trit with the other eight fixed; the span-80 threshold for that stricter task is presently an admissible lower bound, not settled here. This is an interior result, not a failure in the prime-2 column.

The search targeted Cauchy's two span-64 shape keys, not the full interval of starting primes. Filtered by small prime congruences, then verified every odd site by trial division. Search range is irrelevant to the lower bound.

```js
const make=(n,k)=>{let v=1;for(let i=1;i<=k;i++)v=v*(n-i+1)/i;return v};
const C=Array.from({length:9},(_,n)=>Array.from({length:n+1},(_,i)=>(-1)**(n-i)*make(n,i)));
const mod=(x,n)=>(x%n+n)%n;
function score(A){
 let a=A.slice(1).map((x,i)=>(x-A[i])/2); const L=a.reduce((s,x,i)=>s+x*C[8][i],0);
 let S=0,T=0,M=[];
 for(let m=7;m>=0;m--)for(let i=0;i<=m;i++){
  const d=a[i+1]-a[i],f=Math.max(0,-d),c=C[m][i];a[i]=Math.abs(d);
  if(c%3)S+=c*f;else{T+=c/3*f;M.push(f%3);}
 }
 return {L,S,T,M,apex:a[0],key:A.map(x=>x%9).join()+'/'+mod(L,9)+'/'+mod(S,9)}
}
const V=[[18013993159,[0,4,24,28,30,40,42,54,60,64],0],[45926051179,[0,22,24,28,30,40,42,54,60,64],3],[12174584287,[0,4,6,10,12,40,42,54,60,64],6]];
function isPrime(n){
 if(n===2)return true;
 if(n<2||n%2===0)return false;
 for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;
 return true;
}
const A=[];
for(const [p,W,k] of V){
 const actual=Array.from({length:33},(_,i)=>2*i).filter(j=>isPrime(p+j));
 if(actual.join()!==W.join())throw Error('consecutive');
 if(W.map(x=>(p+x)%9).join()!=='4,8,1,5,7,8,1,4,1,5')throw Error('marks');
 const s=score(W);
 if(mod(s.L,9)!==2||mod(s.S,9)!==5||s.apex!==k)throw Error('key');
 A.push(s.apex);
}
if(A.join()!=='0,3,6')throw Error('full output fiber');
```
