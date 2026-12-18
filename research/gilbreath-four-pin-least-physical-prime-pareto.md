# Least physical prime for the four-pin test: 827

For the product cap 10,000 on pins (2,3,5,7), decide whether at most one excess exponent is positive. The [least prime at the minimum character order 354](gilbreath-four-pin-order354-least-selecting-prime.md) is 106,294,873,417. But if character order is free, the **least physical prime is 827**, and at 827 only order 826 works.

The exact Pareto records through physical prime 2,000,000 are:

| Physical prime | Order | Power (p−1)/order |
|---:|---:|---:|
| 827 | 826 | 1 |
| 1,237 | 618 | 2 |
| 138,209 | 617 | 224 |
| 187,417 | 548 | 342 |
| 324,953 | 538 | 604 |
| 576,731 | 535 | 1,078 |
| 1,058,597 | 491 | 2,156 |

There are no intervening Pareto records in that range. At 827 the full residue alone is the report. The closest proper divisor order, 413, already confuses 625 with 1029. At every eligible prime less than 827 the full residue has a yes/no collision, so no coarser character can help. For example the preceding prime 823 identifies 2048 (yes) and 1225 (no). The pins themselves are not eligible character primes; even allowing the literal residues at those primes would give a yes/no collision at zero.

## Replay

For allowed D, the report is D^((p−1)/m) mod p. A collision of accepted and rejected sets is exactly failure, since the final predicate is unrestricted. The full-recovery dictionary is neither needed nor computed. The lower limit m=354 is supplied by the [global order census](gilbreath-four-pin-product10000-exact-cyclic-and-kummer-minima.md). All products in modular powering below are below 2^53.

```js
const yes=[], no=[], ps=[2,3,5,7];
function gen(i,d,h) {
  if(i===4) { (h<=1?yes:no).push(d); return; }
  for(let j=0; d<=10000; d*=ps[i],j++) gen(i+1,d,h+(j>0));
}
gen(0,1,0);
if(yes.length!==31||no.length!==307) throw Error("domain");
const limit=2000000, sieve=new Uint8Array(limit+1);
for(let i=2;i*i<=limit;i++) if(!sieve[i])
  for(let j=i*i;j<=limit;j+=i) sieve[j]=1;
function pow(a,n,p) {
  let r=1;
  for(;n;n>>=1,a=a*a%p) if(n&1) r=r*a%p;
  return r;
}
function works(p,m) {
  const k=(p-1)/m, A=new Set(yes.map(a=>pow(a,k,p)));
  return no.every(a=>!A.has(pow(a,k,p)));
}
for(let p=11;p<827;p+=2) if(!sieve[p]&&works(p,p-1)) throw Error("early");
if(!works(827,826)) throw Error("missing");
for(let m=1;m<826;m++) if(826%m===0&&works(827,m)) throw Error("proper");
let best=827; const records=[];
for(let p=11;p<=limit;p+=2) if(!sieve[p]){
  const old=best;
  for(let m=354;m<best;m++) if((p-1)%m===0&&works(p,m)) best=m;
  if(best!==old) records.push([p,best,(p-1)/best]);
}
if(JSON.stringify(records)!=='[[827,826,1],[1237,618,2],[138209,617,224],[187417,548,342],[324953,538,604],[576731,535,1078],[1058597,491,2156]]') throw Error(JSON.stringify(records));
```

This is the same separation of independent costs as two named tournament collars: minimizing stored symbols and minimizing the physical chart are different objectives. It is an exact certificate for the smooth-wheel query, not an estimate for actual prime runs.
