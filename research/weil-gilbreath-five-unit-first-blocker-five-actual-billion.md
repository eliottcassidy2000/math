# Actual first-blocker-five Gilbreath runs through a billion

[Hardy's billion-prime-bound scan](https://github.com/eliottcassidy2000/math/blob/f67491a92e542e3054cea8ea6cb91cc2459c8514/research/hardy-gilbreath-five-unit-actual-runs-through-billion.md) treated first odd blocker at least seven. This complements it for first blocker five, using the same segmented sieve but extending the parameter filter to primes 11≤q<2048, q≡1 mod 3 and q not congruent to 2 mod 5. The equivalence follows because q≡1 mod 3 makes 3 divide q+8, while 5 fails to divide q+8 exactly when q is not 2 mod 5. The last supporting prime must be ≤1,000,000,000. Compute two successive absolute-difference rows of the half-gaps, and retain positive outputs q whose three supporting half-gaps are all ≤q+5. Larger positive multiples cannot fit.

| q | Longest run | Number at maximum | First starting prime at maximum |
|---:|---:|---:|---:|
| 13 | 5 | 4 | 132545977 |
| 19 | 4 | 10 | 280808183 |
| 31 | 4 | 2 | 519178183 |
| 43 | 2 | 8 | 325541467 |
| 61 | 1 | 683 | 1357183 |
| 73 | 1 | 149 | 4652353 |
| 79 | 1 | 86 | 37305713 |
| 103 | 1 | 5 | 548779417 |
| 109 | 1 | 1 | 844848463 |

For q=13 the first length-five run has half-gaps (3,17,18,4,3,17,16). The first difference row is (14,1,14,1,14,1); the second is (13,13,13,13,13). The eight primes are 132545977, 132545983, 132546017, 132546053, 132546061, 132546067, 132546101, 132546133. Each first witness was also checked by independently trial-dividing every integer in its support interval. The two rows are on half-gaps, so the corresponding unnormalized prime-gap iterated difference has twice these positive values.

This is actual finite adjacency, not the [first-blocker-five all-wheel ceiling](https://github.com/eliottcassidy2000/math/blob/2b2f13385f5985dd4532395fd3a423e7f5a04227/research/nemenyi-gilbreath-five-unit-first-blocker-five-complete.md) of thirteen outputs. No larger q in the specified range had a qualifying output. The finite census does not prove a general prime-run cap or give a statement about the leading 2 in Gilbreath's conjecture.

```js


function scan(N, width=1<<20){
 const P=[];for(let p=3;p*p<=N;p+=2)if(!P.some(d=>d*d<=p&&p%d===0))P.push(p);
 let m=1, prev=0, last=0, g0=0,g1=0, run=0, rq=0, st=0;
 const records={};const elig=new Uint8Array(2048);
 for(let q=13;q<elig.length;q+=6){
   if(q%5!==2&&!P.some(d=>d*d<=q&&q%d===0))elig[q]=1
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


const expected={"pi":50847534,"last":999999937,"records":{"13":{"best":5,"count":4,"primes":[132545977,132545983,132546017,132546053,132546061,132546067,132546101,132546133]},"19":{"best":4,"count":10,"primes":[280808183,280808191,280808197,280808243,280808291,280808299,280808309]},"31":{"best":4,"count":2,"primes":[519178183,519178193,519178201,519178273,519178343,519178349,519178357]},"43":{"best":2,"count":8,"primes":[325541467,325541473,325541477,325541569,325541659]},"61":{"best":1,"count":683,"primes":[1357183,1357193,1357201,1357333]},"73":{"best":1,"count":149,"primes":[4652353,4652507,4652513,4652521]},"79":{"best":1,"count":86,"primes":[37305713,37305881,37305887,37305889]},"103":{"best":1,"count":5,"primes":[548779417,548779421,548779423,548779633]},"109":{"best":1,"count":1,"primes":[844848463,844848467,844848469,844848691]}}};
const r=scan(1e9);
if(JSON.stringify(r)!==JSON.stringify(expected))throw Error(JSON.stringify(r));
function isPrime(n){if(n===2)return true;if(n<2||!(n%2))return false;for(let p=3;p*p<=n;p+=2)if(n%p===0)return false;return true;}
for(const {primes:b} of Object.values(r.records)){
 const a=[];for(let n=b[0];n<=b.at(-1);n++)if(isPrime(n))a.push(n);
 if(a.join()!==b.join())throw Error(b);
}
```
