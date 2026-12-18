# The strict span-150 tapes have non-independent interlopers before their first wheel obstruction

Both [shortest strict width-seven templates](https://github.com/eliottcassidy2000/math/blob/7a7882e7581d93cd3d2346a8269cd3af95e70183/research/gilbreath-width-seven-sharp-wheel-admissible-span-150.md) have 62 individually admissible intervening sites. [Parmenides's count](https://github.com/eliottcassidy2000/abstract-structures/blob/285125ea5c3f485c1d9286b7a2881f724bd56482/abstract-concepts/gilbreath-strict-span150-prime-interloper-histograms.md) shows no forbidden pairs or triples on either tape. Nevertheless, the exact singular series is **smaller in aggregate than the inhomogeneous independence prediction** based on all the individual site weights: by at least 0.99% for pairs and 2.97% for triples, on both tapes.

The arithmetic comparison is exact. Its interpretation as a conditional frequency is under the usual Hardy–Littlewood leading asymptotic for each of finitely many fixed tuples. No assumption is made about shorter intervals or about the actual existence of the consecutive strict tapes.

## Three conditional factorial moments

Use half-offsets A=(0,1,25,36,124,142,145,150), B=(0,1,22,40,121,144,145,150). For T=A or B let K count intervening primes among the 143 unmarked odd positions in the ordinary interval after requiring all eight marked sites prime. Let
```
C_j(T) = sum over j-site sets E of S(2(T∪E))/S(2T).
```
Then the conditional mean of binom(K,j), over starting points up to X, is asymptotic to C_j(T)/(log X)^j. This follows directly by expanding binom(K,j) into distinct site events. The same coefficient leads the conditional probability of at least j interveners: the difference is O of the next factorial moment, since the number of possible sites is fixed. One only needs the leading Hardy–Littlewood term for each applicable tuple, as in the [first-moment calculation for the tied span-65 pair](https://github.com/eliottcassidy2000/math/blob/55fbb25be5d38aef01c3ad305ca3a0e833167be0/research/heraclitus-gilbreath-span65-consecutive-interloper-penalty.md).

The exact ratios C_j(A)/C_j(B), rounded here, are:

| j | Number of locally admissible extra sets on either tape | Coefficient ratio A/B |
|---:|---:|---:|
| 1 | 62 | 0.9972890101 |
| 2 | 1,891 | 0.9947929308 |
| 3 | 37,820 | 0.9925166248 |

Thus identical legal counts at all these orders do not give identical coefficients.

## Compare with independent sites of the same individual weights

Let w_h=S(2(T∪{h}))/S(2T), and let I_j be the sum over distinct j-sets of products of those individual weights. This is the proper independence benchmark, rather than C_1^j/j!, which counts repetitions. For the finite primes through 150, the ratios C_j/I_j before the tail are:

| j | A | B |
|---:|---:|---:|
| 2 | 0.9900717846 | 0.9897565269 |
| 3 | 0.9702020780 | 0.9692691189 |

These numbers are rounded rational values. The omitted factor is common to the two tapes and strictly less than 1. Indeed for p>150 all half-offsets are distinct; writing z=p−8, the joint-versus-product factor is ((z−j)/z)/((z−1)/z)^j. For j=2 it is 1−1/(p−9)^2; for j=3 it is 1−3/(p−9)^2−2/(p−9)^3. The products converge to positive numbers. Thus the negative aggregate correction is rigorous for the singular-series coefficients. It occurs before any of these sets is forbidden, and it is not explained by the exclusion of repeated sites.

## Exact finite replay

For odd p≤150 put D_p=p−ν_p(T). Each j-set contributes N_E=product_p [p−ν_p(T∪E)] over a common denominator D=product_p D_p, after removing common normalization factors. If S_j is the sum of N_E over size j and Q_j is the jth elementary symmetric sum of the singleton numerators, then the finite ratios are S_j(A)D(B)/(S_j(B)D(A)) and S_j D^(j−1)/Q_j respectively. Use exact integers throughout:

```js
const A=[0,1,25,36,124,142,145,150],B=[0,1,22,40,121,144,145,150];
const P=[];for(let p=3;p<=150;p+=2)if(!P.some(q=>p%q===0))P.push(p);
function w(T){
 const O=P.map(p=>new Set(T.map(x=>x%p))),M=P.map((p,i)=>p-O[i].size);
 const D=M.reduce((a,x)=>a*BigInt(x),1n);
 const all=Array.from({length:149},(_,i)=>i+1).filter(x=>!T.includes(x));
 const L=all.map(x=>P.map((p,i)=>O[i].has(x%p)?-1:x%p)).filter(v=>v.every((x,i)=>x<0||M[i]>1));
 const S=[0n,0n,0n,0n], E=[1n,0n,0n,0n], J=[];
 function walk(start,d){
  if(d){
   let N=1n;
   for(let i=0;i<P.length;i++){
    let q=0;
    scan:for(const [u,l] of J.entries()){
     const v=L[l][i]; if(v<0)continue;
     for(let j=0;j<u;j++)if(L[J[j]][i]===v)continue scan;
     q++;
    }
    N*=BigInt(M[i]-q);if(!N)return;
   }
   S[d]+=N;
   if(d===1)for(let j=3;j>=1;j--)E[j]+=N*E[j-1];
  }
  if(d<3)for(let j=start;j<L.length;j++){J.push(j);walk(j+1,d+1);J.pop();}
 }
 walk(0,0);
 return {D,S,E};
}
const a=w(A),b=w(B);
const exact=[
 ["36627498450292569136056680242267946940687","36727065154605151763889290960929685504000"],
 ["3066356197378912235249877998561500893620140856493","3082406501425328843909255218012939277788050713600"],
 ["637727902870493480127581161549616395198823220198177","642536242644204282903531304570583056979714342912000"]
];
for(let j=1;j<=3;j++){
 const [u,v]=exact[j-1].map(BigInt);
 if(a.S[j]*b.D*v!==b.S[j]*a.D*u)throw Error("ratio");
}
for(const z of [a,b])for(const [j,limit] of [[2,9901n],[3,9703n]])
 if(10000n*z.S[j]*z.D**BigInt(j-1)>=limit*z.E[j])throw Error("independence bound");
```
