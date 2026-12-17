# One unitary-factor cube for all constant-ratio alternating eta aliases

The [five-read reduction](https://github.com/eliottcassidy2000/math/blob/515741d6160f373b466c33f6fdc0aa05ae45fd94/research/gilbreath-eta-first-row-one-erasure-one-lie-and-alternating-alias.md) isolates one possible obstruction below 2^64: two different consecutive prime blocks agree at positions 1,3,5, and the three sampled ordinary gap ratios are the same. Here is an integral normal form and an exact candidate enumerator for that remaining case. It applies to any number of nonoverlapping sampled pairs.

For each sampled pair write its endpoints as c_i−h_i,c_i+h_i, with h_i and c_i positive integers. The eta report equals c_i h_i/6. Write h=gH and c=kC with g and k the respective gcds, so each integer vector H,C is primitive. Then **every constant-ratio rival with positive odd prime endpoints** has the form

    endpoints of pair i:  k' C_i ± g' H_i,
    g' k' = K := g k,  gcd(g',k')=1.

The two primitive vectors are invariant under a rational common change of gap scale and reciprocal change of midpoint scale. Integrality is equivalent to integral g',k' because primitive means a linear combination with integral coefficients is 1. Any prime dividing both scales would divide both endpoints of every sampled pair; this cannot happen for distinct positive primes. Conversely any unitary factorization produces the same selected eta reports, subject to checking order, positivity, primality and the intervening consecutivity conditions. In the five-read application all six listed endpoints must be consecutive, so no unreported intermediate primes need to be recovered. This also gives a finite decoder under the constant-ratio promise without supplying a height cap for the rival.

## A local filter before primality

For each prime l dividing K, the entire l-power must be assigned to exactly one of g',k'. If assigned to g', all C_i must be nonzero mod l (unless one of the required endpoints is l itself). If assigned to k', likewise all H_i must be nonzero. For l=2 the exception does not occur when inputs are odd, and for l=3 it does not occur for inputs above 3. Thus these tests independently forbid orientations at individual cube coordinates. At primes l not dividing K, directions couple through the ratio: discard allocations with (k'/g') C_i = ±H_i mod l, except for endpoints equal to l. Neither step proves primality or consecutivity.

## The known four-read collision sits in a tiny cube

On the sampled positions 1 and 3 of starting block 46567,46573,46589,46591,46601, the sampled half-gaps are (3,1) and midpoints (46570,46590). Hence H=(3,1), C=(4657,4659), K=10. The four formally coprime splits (g',k') are (1,10),(2,5),(5,2),(10,1). The last yields composite endpoints. The split (5,2) gives (9299,9329,9313,9323), failing even the required order and prime tests. The split (2,5) yields the already known lower block 23279,23291,23293,23297,23311. Thus the cube distinguishes raw integral factorizations, prime tests and actual adjacent pairs.

This is the paired-gap analogue of the [unitary factor cube for equal full eta tapes](https://github.com/eliottcassidy2000/abstract-structures/blob/58f6490bacc5c2267a371dd7fcc4dd873cf151f0/research/gilbreath-eta-prime-only-aliases-unitary-factor-cube.md). There the invariant is a single squared translation, whereas here each midpoint may move and the common invariant is the gap/midpoint factorization. The distinction is essential. This does not exclude a five-read alias globally or control the Gilbreath wall.

## Exact finite exclusion below 999,999,000

**Five consecutive first-row eta reports correct one wrong report when both blocks have all their primes below 999,999,000.** The argument cited above excludes unequal ratios. For equal ratios, scan the larger-start block, let the smaller block's half-gaps scale by a/b>1 in lowest terms, and test only a dividing the midpoint gcd and b dividing the half-gap gcd. The formulas then give the competing block uniquely. For the sieve below three candidate lists passed the six ordered odd-prime checks, but every one failed consecutivity. The cutoff is stated with a 1,000-site safety margin so the loop's look-ahead prime is present (999999937 is prime, verifiable by trial division). The bit-packed prime array has 62.5 MB; the test uses exact small-integer arithmetic and no probabilistic primality check. It remains open here whether a collision occurs elsewhere below 2^64.

```js
const sweep=()=>{

const N=1000000000,C=new Uint8Array(Math.ceil(N/16));
const get=x=>C[x>>>4]&(1<<((x>>>1)&7)), mark=x=>C[x>>>4]|=1<<((x>>>1)&7);
for(let p=3;p*p<N;p+=2)if(!get(p))for(let j=p*p;j<N;j+=2*p)mark(j);
function gcd(a,b){while(b){let x=a%b;a=b;b=x;}return a;}
function divisors(x){const A=[];for(let j=1;j*j<=x;j++)if(x%j===0){A.push(j);if(j*j!==x)A.push(x/j);}return A;}
const P=[5,7,11,13,17,19];let tried=0;
for(let p=23;P[0]<=N&&p<N;p+=2)if(!get(p)){
 const g0=(P[1]-P[0])/2,g1=(P[3]-P[2])/2,g2=(P[5]-P[4])/2;
 const c0=P[0]+g0,c1=P[2]+g1,c2=P[4]+g2;
 const L=gcd(gcd(g0,g1),g2),R=gcd(gcd(c0,c1-c0),c2-c0);
 if(R>1){for(const a of divisors(R)){
  if(a<=1)continue;
  for(const b of divisors(L)){
   if(a<=b||gcd(a,b)>1)continue;
   const X=[c0/a*b-g0/b*a,c0/a*b+g0/b*a,c1/a*b-g1/b*a,c1/a*b+g1/b*a,c2/a*b-g2/b*a,c2/a*b+g2/b*a];
   if(X[0]<5||X.some((x,i)=>x%2===0||get(x)||(i&&x<=X[i-1])))continue;
   tried++;let good=true;
   for(let i=0;i<5;i++)for(let z=X[i]+2;z<X[i+1];z+=2)if(!get(z)){good=false;break;}
   if(good)return {P,X,a,b,tried};
  }
 }}
 P.shift();P.push(p);
}
return {N,tried};

};
const r=sweep();
if(r.N!==1000000000||r.tried!==3)throw Error(JSON.stringify(r));
for(let d=2;d*d<=999999937;d++)if(999999937%d===0)throw Error('terminal look-ahead prime');
```
