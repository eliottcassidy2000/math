# Find the first arithmetic competitor without enumerating false rays

Continue the [rectangle ray census](https://github.com/eliottcassidy2000/absolute-shtuka/blob/359a53295d2500b8e8cfad5eb46b62a93fce4bef/sources/project11-slack-exact-ray-census.md) and the [named packet union decoder](https://github.com/eliottcassidy2000/math/blob/eda0dee9f55cff894540bd513445b41069dbf636/research/project11-slack-named-packet-union-and-ray-decoder.md). The earlier direction-first algorithm avoids guessing bad packets, but may have to inspect spurious rays. This complementary algorithm pays for labeled error supports and unit filtering, and finds the first **true height threshold** with no false-ray iteration.

Let m>1, pairwise coprime packet moduli R_i, total M, observed address r modulo M, and allowed bad product B be given. A physical pair is (c,Q) with Q>0, z=Q−mc in [0,m−1], and gcd(Q,M)=1. It is accepted when the product of all packets where c≠rQ is ≤B. Fix a suitably validated primitive reference c₀/Q₀.

For each product b≤B of whole packet moduli put L_b=mM/b and a_b=1−mr mod L_b. Permitting errors on that named support is exactly the original-height strip
```
1≤Q≤X, 0≤z≤m−1, z ≡ a_b Q mod L_b, gcd(Q,M)=1.
```
Indeed z−(1−mr)Q=−m(c−rQ). The strip forces z=Q mod m, so c=(Q−z)/m is an integer and c=floor(Q/m). No locator multiplier appears in Q. If a smaller error support is contained in a larger allowed one, its strip is contained in the larger one; thus considering only maximal named supports suffices.

For a squarefree divisor e of rad(M), impose e|Q, write Q=e v, and count v≤X/e by the two standard floor sums with slope a_b e mod L_b and height m−1. Inclusion–exclusion over the primes of M gives exactly C_b(X), the number of physical points satisfying the unit condition. If the reference does not pass the good packets of this b, none of its unit multiples pass. Otherwise remove precisely the multiples j(c₀,Q₀) for which
```
j ≤ min(floor(X/Q₀),floor((m−1)/z₀)),  gcd(j,M)=1,
```
omitting the second term when z₀=0. This is another elementary inclusion–exclusion count. After this subtraction, the result is monotone in X and is positive precisely when there is a truly competing slope on that support. Binary search over a supplied cap finds the first such denominator on each support; take the minimum. Its first point is primitive automatically: if a common factor reduced it, that factor would be a unit at M, and reduction would preserve packet consistency, reduce the nonnegative remainder, and lower Q. The method is logarithmic in the height cap and uses a factor 2^ω(M) for the unit count and a factor for the number of named supports. It neither enumerates false rays nor promises polynomial complexity when the number of packet primes grows.

## Exact thresholds on the five-packet corrupted replay

Keep m=17, R_i=(25,49,11,17,19), M=4352425, r=3066473, B=49, and target 14/243. Only individual packets can be bad. The first competing primitive **physical** pairs are:
 
| Allowed omitted product | Q | c | z |
|---:|---:|---:|---:|
| 1 | 2416769 | 142162 | 15 |
| 25 | 2380577 | 140033 | 16 |
| 49 | 302248 | 17779 | 5 |
| 11 | 357158 | 21009 | 5 |
| 17 | 160371 | 9433 | 10 |
| 19 | 80204 | 4717 | 15 |

So the exact relaxed uniqueness threshold is **80,203** inclusive. The first competitor is **4717/80204**, missing only packet 19. In contrast the first off-ray in the inflated rectangle appeared at 6,318 but violated its true height limit. The same replay has first prime-denominator competitor **88853/1510511**, and first denominator constrained to a prime power with exponent at least two **59548322/1012321489**, the latter denominator being **31817²**. Both miss only packet 49. Neither latter conditional search enforces any additional source requirement on e or q; these are literal denominator restrictions only.

The prime variant can enumerate the finitely many residue progressions a_b Q=z mod L_b for z=0,…,m−1, then test primality on them up to a certified witness. The exponent≥2 variant needs only primes p≤sqrt(1012321489) and their higher powers through the witness.

```js
const R=[25n,49n,11n,17n,19n], primes=[5n,7n,11n,17n,19n], B=49n,m=17n,r=3066473n,V=[14n,243n], mod=(a,b)=>(a%b+b)%b;
function fs(n,m,a,b){let z=0n;while(true){z+=n*(n-1n)/2n*(a/m)+n*(b/m);a%=m;b%=m;let y=a*n+b;if(y<m)return z;[n,m,a,b]=[y/m,a,m,y%m]}}
let M=R.reduce((a,b)=>a*b,1n);
let d=[{d:1n,s:1n}];for(let p of primes)d.push(...d.map(x=>({d:x.d*p,s:-x.s})));
let loc=[];for(let mask=0;mask<1<<R.length;mask++){let b=R.reduce((p,x,i)=>p*(mask>>i&1?x:1n),1n);if(b<=B)loc.push(b)}
const units=N=>d.reduce((a,x)=>a+x.s*(N/x.d),0n);
const fit=b=>(V[0]-r*V[1])%(M/b)===0n;
function count(X,b){const L=m*M/b,a=mod(1n-m*r,L),Y=m-1n;
 return d.reduce((z,x)=>{let n=X/x.d,w=a*x.d%L;return z+x.s*(n+fs(n,L,w,w)-fs(n,L,w,w+L-1n-Y));},0n);
}
function off(X,b){const j=V[1]-m*V[0],K=X/V[1];return count(X,b)-(fit(b)?units(j===0n?K:(m-1n)/j<K?(m-1n)/j:K):0n);}
const first=(b)=>{let l=0n,h=1n;while(!off(h,b))h*=2n;while(h-l>1n){let k=(h+l)/2n;if(off(k,b)>0n)h=k;else l=k;}let c=h/m,bad=R.filter(s=>(c-r*h)%s!==0n).reduce((a,b)=>a*b,1n);return [b,h,c,h%m,bad].map(String);};
console.log(loc.map(first));
```

Exact bounded search for the denominator restrictions (same constants m,r,M,R,P,mod as above, with P the displayed prime factors):
```js
{
const P=primes;
function eg(a,b){if(!b)return[a,1n,0n];let [g,x,y]=eg(b,a%b);return[g,y,x-(a/b)*y];}
function prime(n){if(n<2n)return false;if(n%2n===0n)return n===2n;for(let d=3n;d*d<=n;d+=2n)if(n%d===0n)return false;return true;}
const competing=Q=>243n*(Q/m)!==14n*Q && P.every(p=>Q%p!==0n) &&
 R.filter(q=>(Q/m-r*Q)%q!==0n).reduce((u,v)=>u*v,1n)<=B;
let best=1012321490n;
for(let b of loc){const L=m*M/b,[g,x]=eg(mod(1n-m*r,L),L),T=L/g;
 for(let z=0n;z<m;z++) if(z%g===0n){
  let Q=mod(z/g*x,T);if(!Q)Q=T;
  for(;Q<best;Q+=T)if(competing(Q)&&prime(Q)){best=Q;break;}
 }
}
if(best!==1510511n)throw Error('prime threshold');
let power=1012321490n;
for(let p=2n;p*p<power;p++)if(prime(p))for(let Q=p*p;Q<power;Q*=p){
 if(competing(Q)){power=Q;break;}
}
if(power!==1012321489n)throw Error('prime-power threshold');
}
```

Archive draws: [MC3's semiprime floor sums](https://github.com/eliottcassidy2000/math/commit/ac1a72430641ef25b30950fdda4c43b337b92e6e) suggest count in each true arithmetic branch before searching; the [primitive honeycomb Farey census](https://github.com/eliottcassidy2000/math/commit/2c36afb6c5a5166c7d676710a41aa3dd62d22578) separates primitive slopes from repeated paths; the [lonely-runner sixty plateau](https://github.com/eliottcassidy2000/math/commit/c04df88c36fde5b2a7ff88e013dc152112e09267) motivates reporting the actual first breakpoint instead of the earlier sufficient-window cutoff. This is a normalized-coordinate test, not a theorem about existence of terminal primes.
