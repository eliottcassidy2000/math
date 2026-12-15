# A finite cover of 21,181 would need a prime above 1.8 quadrillion

The [signed CRT-fiber certificate](https://github.com/eliottcassidy2000/math/blob/8687231bc1c01a1448455a84598198ddc3d6d621/research/sierpinski-five-candidates-large-order-fiber-cover-bound.md) has a height consequence independent of any factoring of large positive-exponent terms. Let r=9,587,737 and consider any finite prime cover. Its forced prime 268,456,637, occurring at exponent −28, has doubling order 28r. If W is the r-free part of the period, then 28|W and the fiber n≡−28 mod W has no coverage by primes of r-free order. At least r distinct primes q must hit that fiber, as each hits at most a 1/r fraction.

Every such prime is q=1+2rj for a positive integer j, and some hit has exponent divisible by 4. Hence −21,181 is a fourth power mod q: from 21,181·2^n=−1 we get −21,181=2^(−n). A necessary weaker test is the quadratic symbol equals 1. Because 21,181=59·359 is squarefree and is 1 mod 4, reciprocity gives

    (−21181/q) = (−1)^((q−1)/2) (q/21181).

The first r admissible j's can be counted **without primality testing q**: just use that symbol and sieve q for the odd primes through 251. All actual q are strictly larger than the wheel's largest prime, so none is rejected merely because it equals a wheel prime. There are fewer than r admissible j below 95,809,875, and exactly r including it. It follows that some covering prime must be **at least 1,837,199,767,005,751**. This is a rigorously computed height floor on a finite cover, not a statement that any particular candidate term is prime. It does not use the full fourth-power restriction.

## Exact replay

```js
function bound(){
const r=9587737,M=100000000,step=2*r,period=4*21181;const table=new Uint8Array(period);
function jac(a,n){a%=n;let t=1;while(a){while((a&1)===0){a/=2;if(n%8===3||n%8===5)t=-t;}if((a&3)===3&&(n&3)===3)t=-t;let c=n%a;n=a;a=c;}return n===1?t:0;}
for(let j=0;j<period;j++){// Quadratic reciprocity for −21181, with 21181 = 59 * 359 ≡ 1 mod 4.
 const q=(1+step*j)%period;table[j]=(q%4===1?1:-1)*jac(q,21181)===1;}
const Q=[];for(let p=3;p<=251;p+=2){if(Q.some(q=>p%q===0))continue;Q.push(p)}
const reject=Q.map(p=>{let x=0;while((1+step*x)%p)x++;return [p,x]});
let total=0;const chunk=new Uint8Array(1000000);for(let a=1;a<=M;a+=chunk.length){let len=Math.min(chunk.length,M-a+1);chunk.fill(0);for(const [p,r0] of reject)for(let j=(r0-a%p+p)%p;j<len;j+=p)chunk[j]=1;let k=a%period;for(let j=0;j<len;j++){if(!chunk[j]&&table[k]){total++;if(total===r)return {j:a+j,primeFloor:1+step*(a+j),total};}if(++k===period)k=0;}}
return {total};}
const out=bound();
if(out.j!==95809875 || out.primeFloor!==1837199767005751 ||
   out.total!==9587737) throw Error(JSON.stringify(out));
console.log(out);
```

The largest Number used for q is below 2^53; the bitwise operations in the Jacobi function are only applied to the small reduced arguments. The replay takes fixed segment memory. This composes the marked CRT fiber with a reciprocity selector; the selector alone would not force even one prime of that size.
