# Every literal 19-bit word at one fixed Gilbreath depth

Extending [Riemann's finite literal census](https://github.com/eliottcassidy2000/math/blob/f843ce31d4052913ebf5ffd64513fae33702646d/research/riemann-gilbreath-all-18-bit-literal-prime-words.md), **all 524,288 length-19 binary words occur at fixed depth 40** on actual consecutive odd primes, with no start-phase restriction. The sharp endpoint cutoff at that depth is **150,981,911**: the last new word is **`0101001111100111011`**, whose first prime is **150,980,801**. At 130 million there were still five missing words at depth 40. Depths 44 and 48 also cover the nineteen-bit alphabet, completing at 159,359,201 and 168,754,309 respectively. This does not claim that depth 40 is the first depth capable of nineteen-bit coverage.

The sieve lists consecutive odd primes in order, takes exact integer differences in half-gap units, and only records a word after 19 successive cells of value at most one. Endpoints therefore arrive in increasing order; the last first-hit endpoint is exact, not just a sufficient bound. A separate ordinary trial division of the terminal interval checks all 59 primes and all intervening composites. Its largest half-gap is 52. The start phase 59 mod 60 restriction remains a genuinely different target: at the 220-million sieve ceiling, only 362,037 of the nineteen-bit words at depth 40 were witnessed in that phase.

```js
const N=150981911,d=40,L=19,mask=(1<<L)-1;
const composite=new Uint8Array(1+(N>>1)),p=new Uint32Array(Math.ceil(1.26*N/Math.log(N)));let n=0;
for(let x=3;x<=N;x+=2)if(!composite[x>>1]){
 p[n++]=x;if(x*x<=N)for(let j=x*x;j<=N;j+=2*x)composite[j>>1]=1;
}
const a=new Uint16Array(n-1);
for(let i=0;i<n-1;i++)a[i]=(p[i+1]-p[i])/2;
for(let j=1;j<d;j++)for(let i=0;i<n-j-1;i++)a[i]=Math.abs(a[i+1]-a[i]);
const seen=new Uint8Array(1<<L);let w=0,b=0,count=0,last=-1,end=0,root=0;
for(let i=0;i<n-d;i++){
 const x=a[i];w=((w<<1)|(x&1))&mask;b=x>1?0:b+1;
 if(b>=L&&!seen[w]){seen[w]=1;count++;last=w;end=p[i+d];root=p[i-L+1];}
}
if(count!==(1<<L)||last!==171835||root!==150980801||end!==N)throw Error("census");
function prime(x){if(!(x&1))return x===2;for(let q=3;q*q<=x;q+=2)if(x%q===0)return false;return x>1;}
const P=[];for(let x=root;x<=end;x++)if(prime(x))P.push(x);
let z=P.slice(1).map((x,j)=>(x-P[j])/2);
if(P.length!==59||Math.max(...z)!==52)throw Error("raw");
for(let i=1;i<40;i++)z=z.slice(1).map((x,j)=>Math.abs(x-z[j]));
if(z.join("")!=="0101001111100111011")throw Error("last witness");
```

These are literal bulk windows, not a claim about the leading column or an infinite full shift on consecutive primes.
