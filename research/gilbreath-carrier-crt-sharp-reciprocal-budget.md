# Sharp reciprocal-budget bounds for the cap-nine length-23 CRT crossover

[Euler's moment expansion](https://github.com/eliottcassidy2000/math/blob/5593aeff97877ff38b1dca18d2a3caa4cff77d65/research/euler-gilbreath-carrier-crt-cubic-crossover.md) says fixing the total reciprocal mass does not fix the crossover. There is an exact extremal answer nonetheless. At fixed mass around the transition, **concentrating the reciprocal weights always favors the 32-site carrier.** The sharp relaxed optimizer packs the largest available reciprocals first, with at most one partial weight. This replaces the moment expansion by a bound valid at the actual fresh-prime cutoff.

For any bank of distinct primes p≥389 let T=Σ 1/(p−27). For two or more primes, the larger carrier wins at T≤log(1+√2). The smaller carrier wins at T>B, where the relaxed upper crossover is

    B = 0.88168180293002228537298679407993315437…
    log(1+√2) = 0.881373587019543…

The optimizer at B uses all 127,945 primes from 389 through 1,698,349 plus a partial weight at the next prime, 1,698,377. The fractional weight is a bounding device, not an assertion that a prime bank reaches B. A single fresh prime always ties. These are wheel phases on the same fixed carriers, not prime adjacency.

## Pairwise transfers with the total held fixed

Write G=−1+4P₁−4P₂+P₄, P_j=∏(1−jx_i), where x_i=1/(p_i−27) for a prime bank. If the sum of a pair a,b is held fixed, their two factors become 1−j(a+b)+j²ab. Thus the coefficient on ab in G is exactly 4(A₁−4A₂+4A₄), with A_j the product over the other rows. This is a named two-row comparison, not a comparison of separate first or second moments. In atlas terms it is the same bookkeeping distinction as the quartic edit bands: contact terms are not determined from the two separate edit counts.

For any 0≤x_i≤1/64 and log 2≤T≤log 3, this coefficient is strictly negative. Indeed the remaining sum t lies between log 2−1/32 and log 3. Writing q=e^(−t), one has

    A₂/A₁ ≥ exp(−t/(1−2/64)) = q^(32/31) > (24/25)q,
    A₄/A₁ ≤ exp(−3t) = q³.

For the lower bound use log(1−u)≥−u/(1−u) with u=x/(1−x); for the upper bound use 1−v≤e^(−v) with v=3x/(1−x). The strict inequality uses log 3/31<1/25. The normalized coefficient is bounded above by 1−(96/25)q+4q³, which decreases on [1/3,13/25] and is negative at 1/3. This interval contains q. Thus replacing a pair by a more unequal pair in the box strictly increases G unless the unordered pair did not change.

Consequently majorization orders G strictly for profiles in this box at the same total, except for permutations. To see why pair transfers suffice, pad shorter profiles with zeros. The standard finite majorization criterion follows by matching the top entry of the less concentrated profile to that of the more concentrated profile by transferring toward equality between two entries straddling the target; remove the matched entry and induct on the remaining sorted list. Each step stays in the box. In particular subdividing each weight into finer pieces lowers G strictly and converges to g(T)=(1−e^(−T))²(e^(−2T)+2e^(−T)−1). Hence a finite bank has G>0 at the diffuse crossing T=log(1+√2). For lower totals with two or more positive weights, append positive weights until the diffuse crossing and use the [one-reversal law](https://github.com/eliottcassidy2000/math/blob/4af5eebc112d51f63267bdb85d82ff6b7aee8771/research/gilbreath-carrier-crt-single-crossing.md): an already nonpositive bank cannot become positive after the second positive weight. Its algebra works for any positive real fresh weights below 1/4.

## Exact upper envelope for distinct-prime budgets

Put b_i=1/(p_i−27) for the increasing list of *all* primes p_i≥389. Each sorted distinct-prime bank has x_i≤b_i. For a given total T, fill b₁,b₂,… up to T with a final remainder; its k-th partial sum is min(T,Σ_(i≤k)b_i). It therefore majorizes every such bank. The envelope is attained in the relaxation x_i≤b_i, in the entire displayed log interval, and it is also bounded below by the diffuse limit there. This is the same operation as saturating the earliest slots of a Ferrers bank, now with the true prime capacities rather than a uniform cap.

As T rises within a slot the upper envelope is affine in the partial weight. At full slots the one-reversal law gives a first positive segment followed by one negative segment. With k=127945, write T_k=Σ_(i≤k)b_i, U=G at the first k full slots and V=4P₁−8P₂+4P₄ at those slots. The rational crossing is exactly B=T_k+U/V: U>0, V>0, and U−V b_(k+1)<0. For B<T≤log 3, majorization and the descending envelope give strict loss. For T>log 3, take a prefix ending at some possibly partial coordinate whose mass is log 3. If the previous full prefix is positive, the slope in that partial coordinate must be strictly negative, so finishing it cannot repair the loss. If the previous prefix is nonpositive, the one-reversal law already makes its next increment strictly negative. All subsequent weights preserve the loss.

The interval certificate (45 decimal places fixed point) gives lower and upper numerators for B:
    
    881681802930022285372986794079933154369178934
    881681802930022285372986794079933154371815934

Each is to be divided by 10^45. This also verifies B lies in the interval where the majorization proof applies. In the *uniform* box x_i≤1/362 with no individual prime capacities, the same solution instead fills 319 full slots and one partial slot, at total ≈0.8832395687671704. Thus treating all primes merely as bounded by the first one gives a strictly weaker upper bound.

## Integer replay

The following encloses products by rounding outward after every rational multiplication. It does not use floating point to locate the sign change. Number arithmetic here is used only for sieve indices; the signed ledger and all reciprocals use integers.

```js
function primeFill(N=2500000,digits=45){
 const Nn=10n**BigInt(digits), U=new Uint8Array(N+1);for(let p=2;p*p<=N;p++)if(!U[p])for(let k=p*p;k<=N;k+=p)U[k]=1;
 const z=[1n,1n,1n].map(v=>[v*Nn,v*Nn]), S=[0n,0n];let k=0,last=0;
 const div=(a,b)=>a/b, up=(a,b)=>(a+b-1n)/b;
 function range(Z){return [-Nn+4n*Z[0][0]-4n*Z[1][1]+Z[2][0],-Nn+4n*Z[0][1]-4n*Z[1][0]+Z[2][1]]}
 for(let p=389;p<=N;p++)if(!U[p]){
  const d=BigInt(p-27), c=[1n,2n,4n];
  const W=z.map(([l,h],i)=>[div(l*(d-c[i]),d),up(h*(d-c[i]),d)]);
  if(range(W)[1]<0n){
    const [l,h]=range(z), deL=4n*z[0][0]-8n*z[1][1]+4n*z[2][0],deH=4n*z[0][1]-8n*z[1][0]+4n*z[2][1];
    if(l<=0n||deL<=0n)throw Error("uncertain signs");
    const tl=div(l*Nn,deH), th=up(h*Nn,deL);
    if(th*d>Nn)throw Error("interpolant exceeds cap");
    return {k,last,next:p,lo:String(S[0]+tl),hi:String(S[1]+th),digits,tailLo:String(tl),tailHi:String(th),prevG:[String(l),String(h)],nextG:range(W).map(String)};
  }
  if(k>=2&&range(W)[0]<=0n)throw Error("not certified positive");
  W.forEach((v,i)=>z[i]=v);S[0]+=div(Nn,d);S[1]+=up(Nn,d);last=p;k++;
 }
 throw Error("raise sieve limit");
}
const a=primeFill();
if(a.k!==127945||a.last!==1698349||a.next!==1698377||
   a.lo!=="881681802930022285372986794079933154369178934"||
   a.hi!=="881681802930022285372986794079933154371815934")throw Error("budget enclosure");
```
