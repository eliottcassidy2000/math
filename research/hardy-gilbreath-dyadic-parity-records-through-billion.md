# Actual prime parity at paired dyadic depths through one billion

Continue [Weil's all-depth census through 10^8](https://github.com/eliottcassidy2000/math/blob/cfa3fb00fe681f2a9101447f5c9472b2bad7745f/research/weil-gilbreath-actual-parity-census-and-large-divisor-barrier.md). On the actual 50,847,533 consecutive odd primes ≤10^9, scan the 22 depths d=m−1,m for m=1,2,4,…,1024. The largest constant parity runs among these 22 rows are still **30 odd at depth 127** and **29 even at depth 128**; the earliest witnesses to both are the original endpoints 640139 and 642281. These are not bounds for every depth through 1024, or for larger primes.

For every one of the **24 earliest extrema** with m≥32, independent trial division of the prime window followed by literal absolute differences shows all entries equal their parity bit as integers. In particular depth 512 has 28 actual ones on the earliest odd maximum, between primes 544517881 and 544528301. The other depth-512 parity maximum, 26 even, is 26 actual zeros between 128954923 and 128964413. This conclusion for the extremizing windows is not an assertion that the full high rows are binary.

| m | d=m−1 even | d=m−1 odd | d=m even | d=m odd |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 19 | 28 | 27 | 28 |
| 2 | 27 | 28 | 27 | 22 |
| 4 | 26 | 27 | 26 | 26 |
| 8 | 24 | 25 | 24 | 25 |
| 16 | 24 | 25 | 24 | 28 |
| 32 | 26 | 26 | 25 | 22 |
| 64 | 23 | 27 | 26 | 22 |
| 128 | 25 | 30 | 29 | 26 |
| 256 | 24 | 23 | 23 | 21 |
| 512 | 24 | 27 | 26 | 28 |
| 1024 | 25 | 25 | 24 | 24 |

## One streaming read of prime residues

For odd primes p_j, let b_j=(p_j−1)/2 mod 2. The base half-gap parity is (1+T)b, with T shifting one prime. A row at depth d has parity (1+T)^(d+1)b. In characteristic two, if m is a power of two:
- At d=m−1 the parity is b_j xor b_(j+m).
- At d=m use the XOR of two adjacent such lag reads.

This gives a finite scan without storing all primes or computing the intervening absolute-difference rows. Keep a ring of the last 2,048 residues and prime values; each row needs only its current run counters. Every recorded witness has length plus offset well below that memory. The sieve follows the [previous actual-prime segmented scan](https://github.com/eliottcassidy2000/math/blob/cd141b90b9aa691f86653db054c94e2e68c35b70/research/hardy-gilbreath-actual-affine-record-1e9-and-reversal-seam.md), but the run test no longer assumes an affine tape.

Each tuple below is (length, first prime, last prime) in the four column order above:
```
[1,[19,727334879,727335379],[28,701575297,701575789],[27,701575297,701575789],[28,547009699,547010291]]
[2,[27,701575297,701575789],[28,547009699,547010291],[27,547009699,547010291],[22,108724493,108725009]]
[4,[26,547009699,547010291],[27,844183201,844183759],[26,844183201,844183759],[26,569166463,569167117]]
[8,[24,697993649,697994441],[25,5360027,5360479],[24,5360027,5360479],[25,412631819,412632419]]
[16,[24,257763083,257763733],[25,705314917,705315613],[24,705314917,705315613],[28,281375473,281376313]]
[32,[26,12182279,12183173],[26,806616227,806617289],[25,12182279,12183173],[22,336036347,336037333]]
[64,[23,553302991,553304959],[27,896460377,896462317],[26,896460377,896462317],[22,844861957,844863413]]
[128,[25,944489303,944492251],[30,640139,642281],[29,640139,642281],[26,261832127,261835367]]
[256,[24,102652531,102657787],[23,161393747,161399059],[23,102652531,102657787],[21,82634023,82639133]]
[512,[24,344117299,344127761],[27,128954923,128964413],[26,128954923,128964413],[28,544517881,544528301]]
[1024,[25,371642309,371663317],[25,939141607,939162397],[24,371642309,371663317],[24,411201191,411221113]]
```

## Replay

```js
function scan(X){
 const ms=[1,2,4,8,16,32,64,128,256,512,1024], K=ms.length, A=new Uint8Array(2048), R=new Int32Array(2048);
 const prev=new Int8Array(K).fill(-1), run=new Int32Array(4*K), rec=new Int32Array(4*K), first=new Int32Array(4*K), last=new Int32Array(4*K);
 const flag=new Uint8Array(Math.floor(Math.sqrt(X))+1), p0=[];
 for(let p=3;p<flag.length;p+=2)if(!flag[p]){p0.push(p);for(let j=p*p;j<flag.length;j+=2*p)flag[j]=1;}
 let j=-1;const B=1<<21;
 for(let lo=3;lo<=X;lo+=2*B){
 let N=Math.min(B,Math.floor((X-lo)/2)+1),hi=lo+2*(N-1),s=new Uint8Array(N);
 for(const p of p0){if(p*p>hi)break;let f=Math.max(p*p,Math.ceil(lo/p)*p);if(f%2===0)f+=p;for(let i=(f-lo)/2;i<N;i+=p)s[i]=1;}
 for(let i=0;i<N;i++)if(!s[i]){
  let p=lo+2*i,b=p>>1&1;j++;A[j&2047]=b;R[j&2047]=p;
  for(let k=0;k<K&&ms[k]<=j;k++){
   let m=ms[k], q=b^A[(j-m)&2047], b0=4*k,p0=prev[k];
   let id=b0+q,f=++run[id];run[b0+(q^1)]=0;
   if(f>rec[id]){rec[id]=f;first[id]=R[(j-m-f+1)&2047];last[id]=p;}
   if(p0>=0){const z=q^p0,id=b0+2+z,f=++run[id];run[b0+2+(z^1)]=0;
    if(f>rec[id]){rec[id]=f;first[id]=R[(j-m-f)&2047];last[id]=p;}}
   prev[k]=q;
  }
 }
 }
 return {N:j+1,rows:ms.map((m,k)=>[m,...Array.from({length:4},(_,t)=>[rec[4*k+t],first[4*k+t],last[4*k+t]])])};
}
const A=scan(1000000000);
if(A.N!==50847533)throw Error("odd prime count");
for(const [m,...R] of A.rows)for(let i=0;i<4;i++){
 const [L,a,b]=R[i], p=[];
 for(let x=a;x<=b;x+=2){let ok=x>1;for(let k=3;k*k<=x;k+=2)if(x%k===0){ok=false;break;}if(ok)p.push(x);}
 let g=p.slice(1).map((x,k)=>(x-p[k])/2);
 for(let d=0;d<m-1+Number(i>=2);d++)g=g.slice(1).map((x,k)=>Math.abs(x-g[k]));
 if(g.length!==L||g.some(x=>(x&1)!==(i&1))||(m>=32&&g.some(x=>x!==(i&1))))throw Error([m,i]);
}
console.log(A);
```
The distinction is the one in the seminar's Rule 90 work: parity is an exact binary projection at every depth, while equality of the integer row to that projection needs a separate check. Neither the lag identity nor these records prove a uniform parity-run bound or the leading wall.
