# Decode Project 11 slack by distinct lattice rays

This extends the [one-rectangle floor-sum decoder](https://github.com/eliottcassidy2000/absolute-shtuka/blob/52b6d0981068f1dce4953852552ecbca998a0f87/sources/project11-slack-error-locator-floor-sum-decoder.md) of Hardy, using Kaczynski’s [unit-B normalized coordinate](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d7a0f9b061d3ebdad7c9e2618f444f4434d0a547/sources/project11-unit-B-chart-and-slack-height-detection.md). The novelty is that distinct rays, not all lattice points, are enumerated after the scalar collinearity bound fails. Normalized coordinates can remain uniquely recoverable even after the rectangle contains a second ray.

## Count and subtract exact repeat mass

Use effective pairwise coprime packet moduli P_i after the known digit loss, CRT pair (r,M), and a multiplicative bad-packet budget B. For V=c/Q, with Q a unit at every retained place, assume Q≤X and 0≤d=Q−mc<m. As in Hardy’s decoder the true point multiplied by its error locator lies in
```
z = a q mod L,  a = 1−mr,  L=mM,
1≤q≤K=BX,  0≤z≤Y=B(m−1).
```
Here z=a q mod L denotes congruence. Assume Y<L, so there is at most one eligible z per q. Let C(N) count all points with q≤N, by two floor sums.

For a known ray with primitive integer direction (u,v), u>0, the smallest positive lattice step is s=L/gcd(L,v−au). Its contributions to C(N) are exactly floor(min(N/u,Y/v)/s), dropping Y/v when v=0. Distinct rays are disjoint since the origin is excluded. Subtract these counts, then binary-search the first N with positive residual. The new point is the first on a new ray. Repeat until the residual at K is zero. For R reported rays this costs O((R+1)log K (log L+R)) arithmetic steps, apart from gcd and validation, not a scan over Q or guesses at the corrupt primes. This is output-sensitive, not a polynomial bound independent of R.

Each ray gives a single rational value (q−z)/(mq). Reduce it to c₀/Q₀ and recheck Q₀≤X, 0≤Q₀−mc₀<m, and gcd(Q₀,M)=1. Those tests are necessary and sufficient for the abstract Euclidean-chart bounds: if a nonprimitive chart exists, its reduced chart also passes, and the reduced chart itself is allowed in this model. Multiply the moduli of the packets where c₀−rQ₀ is nonzero; retain the ray iff the product is ≤B. Thus this returns the **exact** candidate list for the abstract packet model. Source-specific powers or selection constraints are additional, not inferred by the list.

## A sharper uniform certificate before the list

Let U be the maximum product of moduli in a union of two admitted bad-packet sets. The two proposed fractions agree modulo at least M/U in the sense that their cross numerator is divisible by the full product outside their actual union. Since
```
m(c₁Q₂−c₂Q₁) = Q₁d₂−Q₂d₁,
```
its absolute value is at most X(m−1)/m. Therefore U X(m−1)<mM ensures uniqueness, independently of collinearity in the rectangle. In a t-error budget U is just the product of the largest min(2t,#packets) moduli. Under a multiplicative budget one can use any upper bound on the feasible union product, always at most B². The certificate proves uniqueness, not that the hypotheses have a witness.

## Replay and archive transfers

Hardy’s packets have M=4352425, r=3066473, m=17, B=49 and effective moduli 25,49,11,17,19. Here at most one packet can be bad. The B² guarantee ends at X=1926, and the union certificate reaches X=3775. Distinct-ray counting actually gives one ray through X=6317: its first lattice point is (11907,245), giving V=14/243. At X=6318 the second ray starts at (309538,155), with determinant −mM against the first point. Its reduced chart fails the height check, so the exact packet list still consists of 14/243. The replay also compares the floor-sum algorithm with a brute ray count on every residue and height for L=2 through 23.

Three archive moves suggested the refinement:
- [Gilbreath’s 32-step pumping](https://github.com/eliottcassidy2000/math/blob/d564a32e1de9b045f64e908402cac9ddec02970c/research/gilbreath-binary-edge-eight-exact-112-and-pumped-32-phase-lower.md): count the repeat orbit instead of replaying each occurrence. Here the recurrence is exact geometric repetition along a primitive ray.
- [Scalar three-node gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/b72f80722442b6b3563ecf1b5f3b981bece3eada/translations/absolute-shtuka/scalar-three-node-frobenius-gluing-test.md): landing in a comparison chart and satisfying its structure are separate tests. Here a raw lattice ray can fail the original packet constraints.
- [Conic cross-fiber coupling](https://github.com/eliottcassidy2000/abstract-structures/blob/b9f100e592193f7ba81cbe7f178641060af9a433/translations/absolute-shtuka/angular-conic-couples-child-fibers.md): keep a ledger of what survives after quotienting local contributions. Here distinct rays are disjoint, so the quotient count is exactly computable. This is not the conic’s kernel theorem.

The parallel [marked Smith-clock examples](https://github.com/eliottcassidy2000/math/blob/11da2202bd22b61a6c93f81407dcbe594f5d1700/research/marked-smith-clock-first-fourth-order-in-reduced-orders.md) show why aggregate matches are not a substitute for subtracting exact repeated mass: equal low moments need not represent the same packet. None of these arguments transports raw auxiliary slots, proves the source prime selector, or constructs an absolute shtuka.

## Exact height at the first packet ambiguity, with and without a marked divisor

The independently developed [first-ray census](https://github.com/eliottcassidy2000/absolute-shtuka/blob/359a53295d2500b8e8cfad5eb46b62a93fce4bef/sources/project11-slack-exact-ray-census.md) stops the geometric replay at the first competing slope. The packet question goes much farther. Using the [marked divisor move](https://github.com/eliottcassidy2000/math/blob/dd4a575cd3885f2a64f3c34141b890c2757c5fec/research/ramanujan_project11_slack_decoder_known_denominator_factor.md), let Q=Gq with G a **certified** divisor (or G=1 if none is known). Here B admits only the empty error set and single packet errors, so there are just six ways to choose the omitted modulus b=1 or b=P_i. For each b the entire permissible bank is the union of at most m progressions:
```
G(1−mr) q ≡ d mod mM/b,     d=0,…,m−1.
```
This follows by dividing Q−d by m to get c; the congruence simultaneously imposes integrality and the retained packet agreements. Each progression is found by one gcd and modular inverse. Retain Q unit at **all** packets, including the omitted one. Check the value by cross multiplication with 14/243, so repetitions of that value do not create ambiguity. This progression audit enumerates allowed error sets; the ray census above does not.

With G=1, the first actual competitor occurs at **X=80,204**, with (Q,d)=(80,204,15), agreeing everywhere except mod 19. Thus the exact uniqueness horizon is 80,203, not 6,317. With G=9 the horizon is **160,370**: the first alternative is (160,371,10), disagreeing only at the effective mod-17 packet. These are sharp abstract packet thresholds, not thresholds restricted to the original source's prime-power denominators.

## Prime-power impostors

Reinstating the shape Q=p^k (k>0) in this same replay gives a much later first alternative. Filter the exact progressions by prime-power status: no competitor occurs through **1,510,510**, and the prime denominator **1,510,511** occurs with remainder 10 and only mod 49 wrong. If 9 is certified to divide the prime-power denominator, the base is forced to 3. Compute 3^k modulo mM just once per k; for each omitted b the only possible short remainder is the least residue of (1−mr)3^k modulo mM/b. For k≥2, the first two accepted charts have (k,d)=(5,5),(6,15), which give the same 14/243. The first different coordinate has **k=12,245, d=5**, again disagreeing only mod 49. Equality with the original value would require d=5·3^(k−5), so after k=6 the bounded remainder rules it out automatically. This restores one actual source constraint, not the remaining source-selection conditions.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const min=(a,b)=>a<b?a:b;
const mod=(a,m)=>(a%m+m)%m;
function fs(n,m,a,b){
 let s=0n;
 while(true){
  s+=n*(n-1n)/2n*(a/m)+n*(b/m); a%=m;b%=m;
  const y=a*n+b;
  if(y<m)return s;
  [n,b,a,m]=[y/m,y%m,m,a];
 }
}
function rays(L,a,K,Y){
 if(Y>=L)throw Error("require Y<L");
 const seen=[];
 const all=N=>N+fs(N,L,a,a)-fs(N,L,a,a+L-1n-Y);
 function left(N){
  let c=all(N);
  for(const {q,z} of seen)c-=(z?min(N/q,Y/z):N/q);
  return c;
 }
 while(left(K)){
  let lo=1n,hi=K;
  while(lo<hi){const h=(lo+hi)/2n;if(left(h))hi=h;else lo=h+1n;}
  const z=mod(a*lo,L);
  const g=gcd(lo,z),u=lo/g,v=z/g,s=L/gcd(L,v-a*u);
  if(lo!==s*u||z!==s*v)throw Error("missed first point on ray");
  seen.push({q:lo,z});
 }
 return seen;
}
function valid({q,z},m,X,r,packets,B){
 const g=gcd(q-z,m*q),c=(q-z)/g,Q=m*q/g,d=Q-m*c;
 if(Q>X||d<0n||d>=m||packets.some(P=>gcd(P,Q)!==1n))return false;
 return packets.reduce((b,P)=>mod(c-r*Q,P)?b*P:b,1n)<=B;
}
const m=17n,B=49n,M=4352425n,r=3066473n,L=m*M,a=mod(1n-m*r,L),P=[25n,49n,11n,17n,19n];
const assert=(b)=>{if(!b)throw Error("replay failed");};
for(let l=2n;l<24n;l++)for(let a=0n;a<l;a++)for(let Y=0n;Y<l;Y++){
 const K=52n, brute=[];
 for(let q=1n;q<=K;q++){
  const z=mod(a*q,l);
  if(z<=Y&&!brute.some(x=>x.z*q===x.q*z))brute.push({q,z});
 }
 assert(String(rays(l,a,K,Y).map(x=>[x.q,x.z]))===String(brute.map(x=>[x.q,x.z])));
}
for(const [X,k] of [[3000n,1],[6317n,1],[6318n,2]]){
 const R=rays(L,a,B*X,B*(m-1n));
 assert(R.length===k);
 assert(String(R[0].q)+","+String(R[0].z)==="11907,245");
 if(k===2)assert(String(R[1].q)+","+String(R[1].z)==="309538,155");
 assert(R.filter(x=>valid(x,m,X,r,P,B)).length===1);
}
function inverse(a,m){
 let [r,s,x,y]=[mod(a,m),m,1n,0n];
 while(s){const k=r/s;[r,s,x,y]=[s,r-k*s,y,x-k*y];}
 if(r!==1n)throw Error("non-unit");
 return mod(x,m);
}
function alternatives(G,X){
 const hits=[];
 for(const bad of [1n,...P]){
  const l=m*M/bad,a=G*(1n-m*r),g=gcd(a,l);
  for(let d=0n;d<m;d++){
   if(d%g)continue;
   const h=l/g,t=mod((d/g)*inverse(a/g,h),h);
   for(let q=t||h;G*q<=X;q+=h){
    const Q=G*q;
    if(gcd(Q,M)!==1n||Q*5n===243n*d)continue;
    hits.push([Q,d,bad]);
   }
  }
 }
 return hits;
}
assert(alternatives(1n,80203n).length===0);
assert(String(alternatives(1n,80204n))==="80204,15,19");
assert(alternatives(9n,160370n).length===0);
assert(String(alternatives(9n,160371n))==="160371,10,17");
function primePower(N){
 if(N<2n)return false;
 for(let p=2n;p*p<=N;p++)if(N%p===0n){
  do{N/=p;}while(N%p===0n);
  return N===1n;
 }
 return true;
}
assert(!alternatives(1n,1510510n).some(([Q])=>primePower(Q)));
assert(String(alternatives(1n,1510511n).filter(([Q])=>primePower(Q)))==="1510511,10,49");
function firstBase3Alternative(limit){
 let q=1n;
 for(let k=1;k<=limit;k++){
  q=q*3n%L;
  if(k<2)continue;
  for(const b of [1n,...P]){
   const d=mod(q*a,L/b);
   if(d>=m||(k===5&&d===5n)||(k===6&&d===15n))continue;
   return [k,d,b];
  }
 }
}
assert(String(firstBase3Alternative(12245))==="12245,5,49");
```
