# Pass 163/223 — eight third-trace prime valuations repair all established square-trace collisions

Manifest 000148 title only. Independent mathematical extension of [seven-moment cutoff ladder](https://github.com/eliottcassidy2000/math/commit/6c2912ad950e62fc64fa80072fd9cb164c8ec23b).

For all ordinary inverse Ducci axes with even degree 4<=d<=15870 (7934 possible sizes), trusted dimension and square trace leave eight rational kernel directions. Exactly eight selected prime valuations of the *third* trace suffice to repair them all, and fewer can never suffice uniformly. An optimal bank is {2,7,23,29,37,53,67,71}. No full factoring or physical histogram is required in this extra bank.

## Cubic trace formula
For f_d shifted roots lambda, H eigenvalues k/lambda, k=d−1. Elementary symmetric functions e1=f'(1), e2=−kf''(1)/2, e3=k²f'''(1)/6. Newton gives
tr(H³)=f'(1)^3+(3k/2) f'(1) f''(1)+(k²/2)f'''(1).
Using f'''(1)=d(d−1)(d−2)(7−d)/4 and earlier derivatives, cancellations reduce this to
T3(d)=d(d⁴−7d³+21d²−21d+14)/8.
It is positive for all even d>=4 (check 4,6; for d>=8 the d³(d−7) term and the remaining quadratic are positive). Tensor traces multiply, so a third-trace valuation is a linear read sum h_d v_p(T3(d)).

## Rank and exact optimum
The actual dimension+square-trace base matrix, with corrected second block v_p(C(d))−v_p(12), has exactly eight dependencies before and including degree15870, one each at d=8030,10064,10904,11764,12710,15510,15810,15870. This was recomputed with actual trace columns, not only cubic columns. A sparse exact rational kernel basis, ordered by newest dependent degree, gives the following eight extra rows (prime, valuations evaluated on basis):
[[2,["847598","3288518","-3333808","475567","145286","-3416557","2449352","-1080436"]],[7,["38652","163896","-154020","21081","11352","-153921","119346","-60834"]],[23,["513584","1980368","-2059444","307249","92180","-2060149","1479782","-669244"]],[29,["-236778","-908454","872070","-126339","-46998","920184","-660486","299616"]],[37,["-229747","-928945","996875","-140969","-52963","983858","-708793","316949"]],[53,["-43848","-185148","176904","-25821","-12768","176616","-135306","62226"]],[67,["-14514","-73146","61656","-9663","-5502","57534","-48882","39462"]],[71,["30888","121656","-111084","16602","9780","-121929","91092","-38346"]]]
These rows have rank8 mod1000003. Independently the combined matrix of all 7934 degree columns plus these eight rows has rank7934 mod the same prime. Thus reconstruction follows from solving linear equations for the multiplicities. Fewer than eight extra valuation rows impose fewer than eight rational constraints on the base kernel, leaving a nonzero rational relation; clear denominators and double to preserve the signed square trace, and split positive and negative parts to obtain two indistinguishable profiles. This lower bound allows any choice of valuation primes, not just the eight in this bank.

## Compact direct rank replay
Uses exact integer factorization of cubic values below 2^53, BigInt for quartic trace to avoid rounding, and modular sparse column elimination.
```js
const P=1000003,lim=15870,probes=[2,7,23,29,37,53,67,71];
let N=Math.ceil(Math.sqrt(lim**3)),sieve=new Uint8Array(N+1),pr=[];for(let p=2;p<=N;p++)if(!sieve[p]){pr.push(p);if(p*p<=N)for(let j=p*p;j<=N;j+=p)sieve[j]=1}
function fac(n){let f=new Map();n=Math.abs(n);for(let p of pr){if(p*p>n)break;let e=0;while(n%p===0){n/=p;e++}if(e)f.set(p,e)}if(n>1)f.set(n,1);return f}
function pow(a,e){let b=1;while(e){if(e&1)b=b*a%P;a=a*a%P;e>>=1}return b}
function val(x,p){let j=0;while(x%p===0n){x/=p;j++}return j}
let bas=new Map(),dep=[];for(let d=4;d<=lim;d+=2){let c=d**3-10*d*d+17*d-20,v=new Map([...fac(d)].map(([p,x])=>[2*p,x]));for(let [p,x] of fac(c))v.set(2*p+1,x);
v.set(5,((v.get(5)||0)-2+P)%P);v.set(7,((v.get(7)||0)-1+P)%P);for(let [k,x] of v)if(!x)v.delete(k);
let D=BigInt(d),T=D*(D**4n-7n*D**3n+21n*D*D-21n*D+14n)/8n;for(let j=0;j<probes.length;j++){let e=val(T,BigInt(probes[j]));if(e)v.set(-1-j,e)}
while(v.size){let k=Math.max(...v.keys()),b=bas.get(k);if(!b){let inv=pow(v.get(k),P-2);for(let [j,x] of v)v.set(j,x*inv%P);bas.set(k,v);break;}let w=v.get(k);for(let [j,x] of b){let y=((v.get(j)||0)-w*x)%P;if(y<0)y+=P;if(y)v.set(j,y);else v.delete(j)}}if(!v.size)dep.push(d)}
if(bas.size!==7934||dep.length)throw Error("rank");
```

Roots: [anchored elliptic third trace moment](https://github.com/eliottcassidy2000/math/commit/74d8c24ffdfabbdcef71784ff13405f369de1b32), [twisted Rule30 third-tick trace](https://github.com/eliottcassidy2000/math/commit/a18757d59a0f46e96338a87f3a2b6eb6df8edb2d), [eight-probe Gilbreath rise-clock lower bound](https://github.com/eliottcassidy2000/math/commit/2ab29681c2a6723d45fd8b2b1cce6182d43a3da2). Shannon's finite read bank is now on a fixed eight-dimensional arithmetic kernel: a different trace, rather than consecutive power moments, reads the necessary marked defect. Next seek full-spark third-trace banks with a one-lie/erasure budget.
