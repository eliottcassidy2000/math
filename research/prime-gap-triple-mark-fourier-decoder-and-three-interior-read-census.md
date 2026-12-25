# Prime half-gaps: a three-interior-mark census and a universal Fourier decoder

The [5/77 pair-correction collision](https://github.com/eliottcassidy2000/each-problem/commit/b2b1ee2915ab3239e00d8911bd506b5603bbe173) shows that endpoint singular series do not determine the marked triple. Here is an exact much larger finite interior census, and an all-order recovery theorem for a different observer that permits exterior marks. Both concern Euler-product scores, not actual prime counts or consecutive-prime realizations.

## 1. A small physical interior bank, with sharp small exceptions

For a positive half-gap g and interior half-offset 0<a<g write C(g)=prod_{p|g,p>2}(p-1)/(p-2). Write T(g,a) for the triple singular series of {0,2a,2g} up to one fixed positive common normalization. Namely let nu_p be the number of occupied residues of {0,a,g} mod p for odd p. Take T=0 if nu_3=3; otherwise

    T(g,a)=(3-nu_3) prod_{p>=5, p|a*g*(g-a)} (p-nu_p)/(p-3).

This is a finite exact rational score with a common normalizing factor for all triples. The following census is exact:

* For 4<=g<=262144, the vector (C(g),T(g,1),T(g,2),T(g,3)) is injective. All three offsets are genuinely interior.
* For 1<=g<=4096, there are 1630 endpoint-score classes and 13160 unordered tied pairs. The first common interior offset that distinguishes a tied pair has half-offset 1 for 12029 pairs, 2 for 1092 and 3 for 22. The remaining 17 pairs have no distinguishing common interior offset: (1,2^b) for b=1,...,12, and (2,2^(2j+1)) for j=1,...,5.
* No bank of two common half-offsets can distinguish all distinguishable tied pairs in this range. The pair (2,4) forces a=1 (the sole common interior offset). The pair (3,9) then forces a=2: scores at 1 coincide (1), at 2 they are 1 and 5/4. The pair (5,20) ties at 1 (both zero), at 2 (both 3/2), and at 4 (both zero), but differs at 3 (3/2 vs 45/28). Thus {1,2,3} is the unique minimum common bank for the distinguishable pairs in the 4096 census. The exceptions with smaller gap one have no common interior mark; the other exceptions are genuine equal local triple zeros.

An unbounded collision-free statement for the three-mark vector is not asserted. For g=2 versus any odd power of 2 >2, the sole common interior offset 1 makes the triples occupy all three classes mod3 (both scores zero). For g=3 the two possible marks suffice against any tied g>3: equality at both marks would force no p>=5 dividing g(g-1)(g-2), since each nonzero score is 1 times factors strictly bigger than 1. C(g)=2 would then force 3|g; two successive nonmultiples of 3 cannot both be powers of 2 except 1 and 2, impossible for g>3.

Exact reproducible census:

```js
const N=262144,sp=new Int32Array(N+1);
for(let i=2;i<=N;i++)if(!sp[i])for(let j=i;j<=N;j+=i)if(!sp[j])sp[j]=i;
const pf=Array(N+1);pf[1]=[];
for(let k=2;k<=N;k++){let p=sp[k],m=k/p;pf[k]=p===sp[m]?pf[m]:[p,...pf[m]];}
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
function frac(u,v){let d=gcd(u,v);return u/d+"/"+v/d}
function C(k){let u=1n,v=1n;for(let p of pf[k])if(p>2){u*=BigInt(p-1);v*=BigInt(p-2)}return frac(u,v)}
function T(k,a){
 let ps=new Set([...pf[k],...pf[a],...pf[k-a]]),u=1n,v=1n;
 if(!ps.has(3))return "0";
 for(let p of ps){if(p===2)continue;let both=k%p===0&&a%p===0;
  if(p===3){u*=both?2n:1n;continue}
  u*=BigInt(p-(both?1:2));v*=BigInt(p-3);
 }
 return frac(u,v);
}
let seen=new Set();
for(let g=4;g<=N;g++){
 let key=[C(g),T(g,1),T(g,2),T(g,3)].join(";");
 if(seen.has(key))throw Error("collision "+g);seen.add(key);
}
let groups=new Map;
for(let g=1;g<=4096;g++){let k=C(g);if(!groups.has(k))groups.set(k,[]);groups.get(k).push(g)}
let hist={},undist=[];
for(let G of groups.values())for(let i=0;i<G.length;i++)for(let j=i+1;j<G.length;j++){
 let x=G[i],y=G[j],a=1;while(a<x&&T(x,a)===T(y,a))a++;
 if(a===x)undist.push([x,y]);else hist[a]=(hist[a]??0)+1;
}
console.log(seen.size,groups.size,hist,undist);
```

## 2. All-order phase decoder (exterior marks allowed)

Use the normalized conditional triple score

    F_g(a)=S({0,2a,2g})/[2 S({0,2g})], a!=0,g.

The factor 2 removes the prime-2 relative contribution. At odd p the factor local to p is
    f_{p,g}(a)=(1-nu_p({0,a,g})/p)/[(1-nu_p({0,g})/p)(1-1/p)].

It has mean exactly 1 on Z/p. If p divides g, there is a single special residue a=0: f there is p/(p-1), elsewhere p(p-2)/(p-1)^2. If p does not divide g, the two special residues are a=0,g: f there is p/(p-1), elsewhere p(p-3)/[(p-1)(p-2)] (including the p=3 zeros). Hence for every odd prime p and frequency t not divisible by p,

    lim_{X→∞} X^-1 sum_{1<=a<=X,a!=g} F_g(a) exp(-2πi t a/p)
    = { 1/(p-1)^2                              if p|g;
        [1+exp(-2πi t g/p)]/[(p-1)(p-2)]      otherwise. }

This reads the phase of the named interior/exterior mark. The coefficient is not merely a product of prime radicals: if p|g it is purely real, and if p∤g its nonzero imaginary phase uniquely determines the nonzero residue (t invertible). In particular for 1<=g<=K and a prime p>K with p>=5, *one* complex Fourier coefficient recovers g exactly, even when the endpoint C values coincide.

### Justifying the infinite average, with uniform quantitative error

For p>=5 write each f_p as b_p times (1+c_p 1_{p|a}) for p|g, or b_p times (1+c_p(1_{p|a}+1_{p|a-g})) for p∤g. Here b_p is the nonspecial factor, and c_p is 1/(p-2) or 1/(p-3) respectively. The product of b_p converges to a positive value because b_p=1+O(p^-2), uniformly in g; also b_p<=1. All c_p<=3/p. Separate the bounded p=3 local factor.

Expand as a sum over coprime squarefree d,e (with e restricted away from p|g) involving 1_{d|a}1_{e|a-g}, weighted by alpha_g(d,e)<=d_3(d)d_3(e)/(de), where d_3 is the ternary divisor function. At actual a in [1,X] except g, only d<=X and e<=X+g occur. For each fixed d,e the CRT progression modulo de, together with the p=3 weights, has the relevant Fourier mean; the error in its unnormalized sum is O(p), since the additional character has period p along the progression (or is constant). Removing the one a=g term contributes at most O(1) per progression. Summing the coefficient bound gives O(p(1+log(X+g))^6/X) because sum_{d<=Y} d_3(d)/d <=(1+log Y)^3 by direct divisor expansion. The tail of the limiting absolutely convergent series is O((1+log X)^2/X), using sum_{d> X}d_3(d)/d²=O((1+log X)^2/X) by partial summation of the elementary divisor-sum bound.

CRT now factors the limiting series into the stated prime-p Fourier mean and ordinary means 1 at all other odd primes. Thus the total error is O(p(1+log(X+g))^6/X), with absolute constant and g<=K<=X. The possible coefficients at p>K have minimum mutual separation 2 sin(π/p)/[(p-1)(p-2)] of order p^-3. Consequently taking X sufficiently large compared to p^4(1+log p)^7 yields a literal finite bank recovering g from the complex weighted average (the implicit absolute constant can be fixed from the progression/divisor bounds). No conjectural prime asymptotics enter the calculation. This bank can lie far beyond the endpoint, unlike the three-read interior census.

## 3. Archive crosswalk and boundary

[Span-priced singular-series phases](https://github.com/eliottcassidy2000/math/commit/83e299f1a709cee4ebe4fa90637ec7de9fde46bc) proves a multiplicative phase comparison but assumes pure scaling, not new marks. The phase decoder here instead literally retains the translated third mark. [Named joint-only correction ports](https://github.com/eliottcassidy2000/math/commit/7674cb5caaa230ea80b97640e3113e82ec873d00) and [prime-ending circulation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/prime-ending-circulation/README.md) distinguish a joint residue structure from real prime-gap flow. [Pascal prime power unit coupling](https://github.com/eliottcassidy2000/each-problem/commit/5c5f5e18cfa96e4a6d0c8b9601a7c67baacafc25) is a parallel for recovering the low address from a named quotient, not from independent marginal distributions.

This is exact recoverability for singular-series data, not a proof of prime tuples, Hardy-Littlewood triangle deficit, or Gilbreath. In particular a triple score is a statistical weighting, never a certificate that the two endpoints are consecutive primes. The finite-bank test should next be rerun at larger caps and paired with actual consecutive-prime tapes only under independent valid bounds on adjacency.
