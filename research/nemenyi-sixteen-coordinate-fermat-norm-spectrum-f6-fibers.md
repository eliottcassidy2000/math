# The 16-coordinate Fermat norm spectrum and the exceptional F6 four-fiber

Let F_j=2^(2^j)+1, j>=5, base B=2^(2^(j-4)), so F_j=B^16+1. Consider the antipodal adjacent-digit cube whose vertices are sums of B^i, i=0,...,15, chosen with binary coefficients, divided by F_j. A common-lift polynomial phase has image contained in a translate of that cube (the base>=4 antipodal support-packing property). The primary input clocks of a rational binomial polynomial are independent by CRT: each has some prime-power period, so one can change a single primary output while holding all others fixed. Consequently a primary coordinate can vary only if there is a nonzero signed cube difference divisible by the entire complementary prime-power modulus.

We prove:
1. The 16-dimensional cube is a primality equivalence for every *j>=7*: a nonconstant common-lift polynomial phase exists iff F_j is prime. This is **not** a proof of primality or compositeness of the unknown Fermat numbers.
2. F5 and F6 are both genuine lower-base exceptions. In F6 (base16), the only possibly varying component is the prime 67280421310721, and it does vary. The exact maximum image size is FOUR, with two affine types of four-point fibers and no symmetric parallelogram. Its first degree is bounded between ceil((67280421310720)/3) and 67280421310720, not yet determined exactly.

## 1. Exact negacyclic norms

For a signed difference P(B), P in {-1,0,1}[Z], deg P<16, a prime divisor of F_j killing this value divides the cyclotomic norm abs Res(Z^16+1,P). For nonzero P the norm is positive; Parseval and AM–GM give the general ceiling 16^8. Compute the norm recursively: split P=A(Z²)+Z C(Z²), multiply by P(-Z), and reduce A(Y)^2-Y C(Y)^2 modulo Y^8+1. Repeat the same operation through dimensions 8,4,2,1. These are integer operations. Multiplying by Z in the negacyclic ring acts on signed vectors by a signed rotation of exact order32, free on every nonzero vector (since Z^r-1 is nonzero in the cyclotomic field for 0<r<32). Thus instead of 3^16-1 cases one needs exactly (3^16-1)/32=1,345,210 representatives.

The exact census gives 47,929 distinct norms, maximum 2,311,094,272. There are 23,194 distinct prime factors congruent to 1 mod32. Test each by repeated squaring of 2 mod p; a hit of -1 at iteration j says precisely p|F_j. The entire hit table (including the smaller ineligible j=3 rung) is:

|Fermat rung|alias prime|example norm|
|---:|---:|---:|
|3|257|66049|
|5|641|641|
|5|6700417|6700417|
|6|274177|4386832|
|11|319489|2555912|
|11|974849|974849|
|12|114689|917512|
|18|13631489|27262978|

There are no other rungs or primes. For j>=31 the general norm bound itself is enough (prime factor congruence 1 mod2^(j+2)), so only finitely many repeated squares are needed. Each listed prime can actually kill a signed polynomial at the required B: any root of Z^16+1 mod p is a primitive 32nd root, and the substitutions Z→Z^a for odd a map the signed coefficient set to itself up to signed permutation, so a root can be transferred to B.

This establishes unit separation for all j>=7 except 11,12,18. At the three exceptions full rigidity can still be proved:
- At j=11 the two alias primes have product 319489·974849>2,311,094,272, and the additional divisor 167988556341760475137 gives at least one nonalias prime. If the active coordinate is nonalias a difference must vanish mod both alias primes, contradicting the norm bound. If active on an alias, it must vanish on the nonalias prime, impossible.
- At j=12, distinct prime divisors 26017793 and 63766529 are both nonaliases; two such coordinates exclude *any* active coordinate.
- At j=18, in addition to the single alias 13631489, the divisor 81274690703860512587777 and the remaining complementary cofactor are coprime with one another and with the alias. Each is >1; thus there are at least two nonalias prime factors, without needing to factor that giant cofactor. Integer modular checking verifies all these assertions. The divisor leads are from the [Fermat Search factor table](https://www.fermatsearch.org/factors/faclist.php) and [Brent's Fermat-factorization survey](https://maths-people.anu.edu.au/brent/pd/rpb161tr.pdf).

Consequently no nonconstant phase exists at any composite F_j for j>=7. A Fermat number cannot be a nontrivial prime power: an even exponent would make it a square in the gap between consecutive squares B_0^2 and (B_0+1)^2 for B_0=2^(2^(j-1)); an odd exponent e>1 gives a nontrivial odd factor 1+p+...+p^(e-1) of F_j−1, impossible. If F_j is prime, any binary-valued indicator polynomial of degree p−1 times a cube edge gives a nonconstant common-lift phase; the primality equivalence follows. The proof is about coherent phases, not a finite-prime cutoff.

## 2. F6 is a four-point, nonrectangular escape

At F6 the two prime factors are p=274177 and q=67280421310721, with only p appearing in the norm census. q is prime by the Lucas criterion: q−1=2^8·5·47·373·2998279 (the listed factors are prime by trial division), 3^(q−1)=1 mod q, and 3^((q−1)/l) differs from one for every listed prime l. The smaller prime is also verified by trial division. Thus only q can vary, since changing p would require a difference invisible modulo q.

Group all 65536 binary vertices by the value of Σ b_i16^i mod274177. Their exact fiber-size histogram is

    size 1: 42816
    size 2: 8448
    size 3: 1728
    size 4: 160.

A fiber becomes a common-lift phase palette in the q-coordinate by subtracting a chosen vertex and dividing the differences by 274177, modulo q. For example masks 162,6348,31092,40663 give the four values
    0,1090781424,280330825968,4206121374209.
Every palette can occur as the image of some polynomial (interpolation over F_q), so this is an attained exact cap, not just an upper bound.

Among all 1728 triple and 160 quadruple palettes no triple is an arithmetic progression and no quadruple admits an opposite-pair sum equality. The quadruples fall into precisely two affine equivalence classes (canonicalization over all ordered pairs mapped to 0,1):
    (0,1,12353291467773,67017607164977), multiplicity 32;
    (0,1,15184175702330,61782799335916), multiplicity 128.
Thus the geometry is not the centrally symmetric 101 rectangle. A nonconstant polynomial with such an alphabet has degree at least ceil((q−1)/3): interpolate a two-level indicator of one used vertex by a polynomial of degree at most 3 in the image value. The result is nonconstant and binary, hence degree>=q−1 by the finite-field sum argument. Images of size three require degree at least ceil((q−1)/2), and size two require q−1. The general size-four bound is the one stated; the binary witness proves the upper bound q−1. Neither bound is asserted sharp for F6.

## 3. Replay

The code below uses ordinary exact integer arithmetic (all intermediate coefficients are bounded within 2^53: at the successive norm reductions bounds 16,2048,16777216 and twice the square of the actual two-coordinate maximum; an exact norm is at most 16^8, and the final degree-two norm is a sum of two squares, each bounded by it). Independently 150 randomly generated degree-15 signed vectors agree with exact BigInt Bareiss negacyclic determinant reads.

```js
const k=16,N=3**k,top=3**(k-1),mid=(N-1)/2,seen=new Uint8Array(Math.ceil(N/8)),norms=new Set();
function norm(a){while(a.length>1){let n=a.length/2,b=Array(n).fill(0);
 for(let i=0;i<n;i++)for(let j=0;j<n;j++){let t=i+j;b[t%n]+=(t<n?1:-1)*a[2*i]*a[2*j];t++;b[t%n]-=(t<n?1:-1)*a[2*i+1]*a[2*j+1]}a=b}
 return Math.abs(a[0])}
let max=0,orbits=0;
for(let m=0;m<N;m++){if(seen[m>>3]>>(m&7)&1)continue;
 let z=m;do{seen[z>>3]|=1<<(z&7);let last=Math.floor(z/top);z=(z%top)*3+2-last;}while(z!==m);
 if(m===mid)continue;let a=[],v=m;for(let j=0;j<k;j++){a.push(v%3-1);v=Math.floor(v/3)}
 let r=norm(a);orbits++;max=Math.max(max,r);norms.add(r)
}
let ps=[];for(let p=2;p*p<=max;p++){let prime=true;for(let z=2;z*z<=p;z++)if(p%z===0){prime=false;break}if(prime)ps.push(p)}
let alias=new Set();for(let N of norms){let n=N;for(let p of ps){if(p*p>n)break;if(n%p===0){if(p%32===1)alias.add(p);while(n%p===0)n/=p}}if(n>1&&n%32===1)alias.add(n)}
let hits=[];for(let p0 of alias){let p=BigInt(p0),v=2n;for(let j=0;j<=31;j++){if(v===p-1n){hits.push([j,p0]);break}if(v===1n)break;v=v*v%p}}
console.log(orbits,norms.size,max,alias.size,hits);
const B=16n,p=274177n,q=(B**16n+1n)/p,groups=new Map(),vals=[];
for(let mask=0;mask<65536;mask++){let z=0n;for(let i=0;i<16;i++)if(mask>>i&1)z+=B**BigInt(i);vals.push(z);let v=String(z%p);if(!groups.has(v))groups.set(v,[]);groups.get(v).push(mask)}
let hist={},ap=0,rect=0,types=new Map();
const mod=x=>(x%q+q)%q,pow=(a,k)=>{let r=1n;for(;k;k>>=1n,a=a*a%q)if(k&1n)r=r*a%q;return r};
for(let a of groups.values()){let n=a.length;hist[n]=(hist[n]||0)+1;if(n<3)continue;
 let v=a.map(x=>mod((vals[x]-vals[a[0]])/p));
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)for(let l=0;l<n;l++)if(new Set([i,j,l]).size===3&&mod(v[i]+v[j]-2n*v[l])===0n)ap++;
 if(n===4){for(let j=1;j<4;j++){let [c,d]=[1,2,3].filter(x=>x!==j);if(mod(v[0]+v[j]-v[c]-v[d])===0n)rect++}
 let canon=null;for(let i=0;i<4;i++)for(let j=0;j<4;j++)if(i!==j){
 let z=v.map(x=>mod((x-v[i])*pow(mod(v[j]-v[i]),q-2n))).sort((a,b)=>a<b?-1:a>b?1:0),s=z.map(String).join(",");
 if(canon===null||s<canon)canon=s}types.set(canon,(types.get(canon)||0)+1)}
}
console.log(hist,ap,rect,[...types]);
```

Archive mechanisms: [March Fibonacci–Eisenstein companion norms](https://github.com/eliottcassidy2000/math/commit/1a09dfdec7c5bfdd4c926c3340fb9c51a2bbb7f1), [negacyclic whole-clock Gaussian completion](https://github.com/eliottcassidy2000/math/commit/d1ec7e9c5c3e0dd5fbae6fd607c3affa05ea7f45), [Fermat factor recovery in the unweighted projective quotient](https://github.com/eliottcassidy2000/math/commit/f25e8737588a2abd4606b8f3fda73cbbe944d0ba). Norm invariance certifies named orbit reduction and the extra CRT coordinate remains physically detectable.
