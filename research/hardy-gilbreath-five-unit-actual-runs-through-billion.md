# Actual five-unit Gilbreath runs through a billion

The [all-wheel collar theorem](https://github.com/eliottcassidy2000/math/blob/ef572e465915894a46f390c176896697ebf66ea6/research/erdos-gilbreath-five-unit-mod-five-collar-and-full-admissibility.md) and [fixed-q compiler](https://github.com/eliottcassidy2000/math/blob/1b386e70dd7eafa26f342569f8fb2956333d0ff0/research/gilbreath-five-unit-all-wheel-constant-interval-compiler.md) concern admissible words or upper bounds. This is a separate actual-consecutive-prime census.

For consecutive **odd primes**, let g be the sequence of half-gaps and take two rows of absolute differences of g. Fix a prime 11≤q<2048 with q≡1 mod 3 and first odd blocker at least 7, equivalently q≡7 mod 30. Keep a positive q-divisible run in the second normalized row only if every underlying half-gap is at most q+5. Each positive output in a kept run is exactly q, since positive second differences are at most q+4<2q. This is the cap and output convention of the five-unit collar problem. Require the last prime supporting the run to be ≤10^9.

| q | Longest run | Number attaining that maximum | First starting prime attaining it |
|---:|---:|---:|---:|
| 37 | 3 | 1 | 588709049 |
| 67 | 1 | 401 | 14246971 |
| 97 | 1 | 14 | 240485249 |

No other prime q in the stated range gives any positive qualifying output. The unique three-output witness comes from the five consecutive half-gaps **4,42,41,3,4**, producing first normalized difference row **38,1,38,1** and then **37,37,37**. The six primes are 588709049, 588709057, 588709141, 588709223, 588709229, 588709237. This witness is a consecutive segment of the recurrent collar cycle, not evidence that any extremal collar is attained.

## Why the scan is exhaustive within its range

An odd segmented Eratosthenes sieve counts every prime ≤10^9 (50,847,534 total, ending at 999999937). A second-row value uses only the last three adjacent half-gaps. At each prime arrival the scan computes that value exactly, checks the cap on the three gaps, and extends the counter only if the current qualifying q equals the previous one. Thus a full run is checked on the union of its supporting raw gaps, including the transitions between sieve segments. It tracks the first attaining start and counts all windows of the final maximal size. Independently trial-dividing every integer between the first and last prime of each tabulated witness verifies both primality and adjacency. The coverage endpoint applies to **last** supporting prime, not starting prime. No assertion is made above the scan height, for q outside the range, for uncapped gaps, or about the leading 2 in Gilbreath's conjecture.

## Replay

```js

function scan(N, width=1<<20){
 const P=[];for(let p=3;p*p<=N;p+=2)if(!P.some(d=>d*d<=p&&p%d===0))P.push(p);
 let m=1, prev=0, last=0, g0=0,g1=0, run=0, rq=0, st=0;
 const records={};const elig=new Uint8Array(2048);
 for(let q=37;q<elig.length;q+=30){
   if(!P.some(d=>d*d<=q&&q%d===0))elig[q]=1
 }
 const ring=new Int32Array(64),a=new Uint8Array(width);
 for(let L=3;L<=N;L+=2*width){
  const H=Math.min(N,L+2*(width-1)),len=1+((H-L)>>1);a.fill(0,0,len);
  for(const p of P){if(p*p>H)break;let s=Math.max(p*p,Math.ceil(L/p)*p);if(!(s&1))s+=p;for(let j=(s-L)>>1;j<len;j+=p)a[j]=1;}
  for(let i=0;i<len;i++)if(!a[i]){
   const x=L+2*i;ring[m&63]=x;
   if(m>=4){
    const g2=(x-prev)/2,q=Math.abs(Math.abs(g2-g1)-Math.abs(g1-g0));
    if(elig[q]&&Math.max(g0,g1,g2)<=q+5){
     if(rq===q)run++;else{run=1;rq=q;st=m-3;}
     const rec=records[q]??(records[q]={best:0,count:0,primes:[]});
     if(run>rec.best){rec.best=run;rec.count=0;rec.primes=Array.from({length:run+3},(_,j)=>ring[(st+j)&63]);}
     if(run===rec.best)rec.count++;
    }else{run=0;rq=0;}
    g0=g1;g1=g2;
   }else if(m>=2){g0=g1;g1=(x-prev)/2}
   prev=x;last=x;m++;
  }
 }
 return {pi:m,last,records};
}

const r=scan(1e9);
const expected={"pi":50847534,"last":999999937,"records":{"37":{"best":3,"count":1,"primes":[588709049,588709057,588709141,588709223,588709229,588709237]},"67":{"best":1,"count":401,"primes":[14246971,14247113,14247119,14247127]},"97":{"best":1,"count":14,"primes":[240485249,240485251,240485257,240485461]}}};
if(JSON.stringify(r)!==JSON.stringify(expected))throw Error(JSON.stringify(r));
function trial(n){
 if(n<2)return false;if(n%2===0)return n===2;
 for(let p=3;p*p<=n;p+=2)if(n%p===0)return false;
 return true;
}
for(const {primes:a} of Object.values(r.records)){
 const b=[];for(let x=a[0];x<=a.at(-1);x++)if(trial(x))b.push(x);
 if(String(a)!==String(b))throw Error("witness not consecutive");
}
```
