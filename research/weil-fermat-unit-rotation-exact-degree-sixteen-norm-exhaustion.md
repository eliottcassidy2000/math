# A unit rotation orbit at every Fermat dimension, and a 16-digit norm exhaustion

2026-12-22, weil. The independent cube packing work [Shannon](https://github.com/eliottcassidy2000/math/commit/48d4c52564f77357f9802ffb793ce79ac20d938a) and the eight-digit norm audit [Hadamard](https://github.com/eliottcassidy2000/math/commit/efb6e913fabd452fe73548d06f25affdf4ce1961) distinguish a genuine common clean lift from a product of individually compatible prime charts. This note gives (i) an all-dimension exact *single orbit* degree theorem; (ii) a separate exhaustive 16-digit norm spectrum requiring no sieve of possible factor primes; (iii) an explicit bound for the F6 base-16 degree problem.

## 1. Single signed rotation orbit: exact prime-only criterion at all sizes

Let n=2^ell≥2, B=2^(2^k) with k≥1, m=B^n+1=F_(k+ell). Put L=1+B+…+B^(n−1), and W={sum of n digits 0/1 in base B}. A word w∈W has a clean periodic representative using its block followed by its bitwise complement:
    x_w = [B^n w+(L−w)]/(B^(2n)−1)
        = w/m + L/(B^(2n)−1).
Thus any translate of W has a common adjacent-digit lift. In centered coordinates use C=2W−L. Multiplying by B modulo m rotates the signed digit vector negacyclically. The all-plus vector c0=L is a unit mod m: (B−1)L=B^n−1≡−2, and B−1 is coprime to m. Its orbit O={c0 B^j:0≤j<2n} consists of distinct unit labels.

For every prime divisor p of m, B has exact order 2n, since B^n≡−1 mod p and n is a power of two. Therefore every difference of distinct orbit points is a unit modulo m. On a composite Fermat m there are at least two distinct primes (a square is impossible between B^n and the next square; an odd prime-power exponent would produce an odd factor in p^a−1, which is a power of two). If a binomial polynomial phase has values in a translate of O and is nonconstant, its CRT primary image is the product of the primary images: binomial sequences mod each p^a have a period dividing p^(a+floor(log_p d)) for degree d. Varying one primary input while keeping others fixed would produce two distinct orbit labels equal modulo another divisor prime, contradiction.

If m=p is prime, the exact minimum degree of a nonconstant polynomial phase on this same orbit is
    d_min=(p−1)/n.
For an irreducible quadratic Q(x)=x²−u with u a nonsquare, g(x)=c0 Q(x)^((p−1)/(2n)) maps into O and has this degree (<p); subtract g(0) and divide by 2 in the field to normalize the digit-word phase. For the lower bound, translate and scale back to a polynomial g with image in O. Then g^n has only two possible values ±c0^n. If nonconstant, affinely normalize it to a 0/1 function; its sum over F_p is a nonzero integer mod p, whereas any polynomial of degree <p−1 has sum zero. Hence nd≥p−1. If g^n is constant and g nonconstant, its polynomial equation of degree nd must have p roots, giving nd≥p. This proves exactness. In the binomial phase formulation one may restrict to d<p when proving the lower bound, since larger d already exceed the constructive threshold.

Thus the *single unit orbit* reformulates Fermat primality at every eligible dimension without any exceptional composite. The full cube can be richer, as the known F5 and F6 examples show; no equivalence is asserted for arbitrary composite cube images or arbitrary nonunit orbits. This is a reformulation, not a proof of the five-prime cutoff.

## 2. Exhaust the 16-digit signed cyclotomic norm, not the possible divisor primes

For any nonzero P(Z)=sum_(i=0)^15 a_i Z^i, a_i∈{−1,0,1}, define N(P)=|Res(Z^16+1,P)|, its absolute norm in the primitive 32nd-root field. Parseval and AM–GM give N(P)≤16^8=2^32. If c|m and P(B)≡0 mod c, then c|N(P) in full multiplicity: the integer row (1,B,…,B^15) sends the matrix of multiplication by P in Z[Z]/(Z^16+1) to zero modulo c. This row is primitive, so a unimodular row completion shows that its determinant is divisible by c. Evaluation mod a composite divisor needs no primality.

Exact recursion for the norm: write P(X)=A(X²)+X D(X²). Pair opposite complex roots, obtaining the norm one level lower of A(Y)^2−Y D(Y)^2 reduced modulo Y^(n/2)+1. All products are integer negacyclic convolutions. Signed rotation divides the nonzero word space into orbits of exactly 32 because a nonzero word fixed by any nontrivial rotation subgroup would be fixed by negation. One representative per orbit suffices for norms; we nevertheless account for every orbit's multiplicity.

The exhaustive 16-digit census has:
- 1,345,210 nonzero signed rotation orbits plus zero, covering all 3^16 words;
- 47,929 distinct **nonzero** norms;
- maximal norm 2,311,094,272 = 2^15·70529, attained by exactly 512 signed words.
- A maximizing vector is (−1,−1,−1,1,1,−1,−1,1,−1,1,−1,−1,−1,−1,−1,−1). Signed rotation and odd-index decimation generate all 512, a free orbit of the 32·16-element affine cyclotomic action.

For comparison in dimension eight the max is 7^4=2401, exactly 64 maximizing words, all having weight seven. Signed rotation and odd-index decimation of (−1,−1,1,−1,0,−1,−1,−1) give exactly those 64 (stabilizer of size two). There is a precise connection to the project's recurring 64-register theme: a negacyclic norm extremum with one absent coordinate, not an asserted equivalence to all size-five metagraph tilings. The norms at n=8 reach the Parseval bound 7^4 at those witnesses, hence their negacyclic convolution matrices are weight-seven conference-type matrices. The 16-digit maximum occurs instead on full support and is strictly below 16^8.

For each of the 47,929 norms, evaluate gcd(N,2^(2^j)+1) by modular repeated squaring. For j≥5 the **entire nontrivial Fermat intersection list** is as follows; each listed value is a prime and no product of two entries occurred:

| Fermat index j | possible norm intersection primes |
|---:|:---|
|5|641, 6700417|
|6|274177|
|11|319489, 974849|
|12|114689|
|18|13631489|

For larger j the universal factor lower bound p≡1 mod 2^(j+2) excludes a prime ≤2^32 (and the replay also checks every j through 31). This gives an independent finite certificate, without enumerating candidate primes or relying on an unknown factoring cutoff.

## 3. Actual cube fibers and exact classification of the possible escapes

For B≥4, any pairwise compatible m-grid differences between clean adjacent-digit tails are signed n-block values divided by m. Indeed the signed difference tape is unique (strict leading-digit dominance), and B^n≡−1 implies antiperiodicity of its digits. Fixing a reference, two such signed block representatives can differ only by coordinates in {−1,0,1}: the putative wrap is impossible since 3L<m, and a nonzero finite signed polynomial with coefficients bounded by 3 cannot vanish at B≥4. Thus the coordinate ranges are ≤1 and the entire compatible set belongs to a translation of W. Conversely the block/complement formula above yields a common anchor for every translated subset.

By CRT independence a nonconstant phase on this cube exists iff some two distinct words coincide modulo the entire complementary factor m/p^a for one prime power p^a||m. Necessity follows by varying just that primary coordinate. Conversely, for such a pair, with difference d0, the phase d0·j^phi(p^a) mod m selects precisely the two labels (including zero after translation), by Euler's theorem and the vanishing on p-nonunits. It is nonconstant as a polynomial function.

The exact block fibers at the listed primes (enumerate all 2^16 words) are:

[{"m":5,"p":"641","B":"4","prime":true,"max":105,"distinct":641,"counts":{"96":1,"100":32,"101":96,"102":256,"103":224,"105":32},"example":["0000000010101011","0000000100000100"]},{"m":5,"p":"6700417","B":"4","prime":true,"max":2,"distinct":65408,"counts":{"1":65280,"2":128},"example":["0000011000001111","0101100011110000"]},{"m":11,"p":"319489","B":"43633","prime":true,"max":3,"distinct":60096,"counts":{"1":54848,"2":5056,"3":192},"example":["0000000001010001","0001011000100010"]},{"m":11,"p":"974849","B":"875724","prime":true,"max":2,"distinct":62976,"counts":{"1":60416,"2":2560},"example":["0000001101010011","0001100010000000"]},{"m":12,"p":"114689","B":"50612","prime":true,"max":4,"distinct":52000,"counts":{"1":40000,"2":10528,"3":1408,"4":64},"example":["0000000000101000","0000001111010011"]},{"m":18,"p":"13631489","B":"7076190","prime":true,"max":2,"distinct":65280,"counts":{"1":65024,"2":256},"example":["0001100010010000","0010010101100111"]},{"m":6,"p":"274177","B":"16","prime":true,"max":4,"distinct":53152,"counts":{"1":42816,"2":8448,"3":1728,"4":160},"example":["0000010001000011","0000100110000000"]}]

Every composite escape is therefore exactly F5 or F6. For j=11, the two allowed primes have product >2^32, and the remaining factor is coprime to both and >1. For j=12 and j=18 there are at least two pairwise coprime factors outside the norm list. Specifically F12 contains 114689,26017793,63766529; F18 contains 13631489 and 81274690703860512587777 with a remaining factor coprime to both. These historical divisors are listed in the [FermatSearch ledger](https://www.fermatsearch.org/factors/composite.php); direct integer division and gcd independently confirm them without assuming any complete factorization. Thus no complementary factor can divide a norm at those three indices. The other composite moduli are excluded by the empty gcd list.

F5 and F6 actually escape in base4 and base16 respectively (n=16). F5's first entry 640 was proved by Shannon. At F6, with primes 274177 and Q=67280421310721, a nonconstant phase must vary only on the Q coordinate, and the cube fiber there has at most four labels. If its degree d were <(Q−1)/3, the first four power sums of its values would vanish modulo Q, since 3d<Q−1. The four-value Vandermonde would force all nonzero actual multiplicities to be zero mod Q, impossible for any nonconstant function. This yields the explicit bracket
    22426807103574 ≤ d_min ≤ 67280421310720.
The upper endpoint is the two-value indicator from a colliding fiber. All 160 four-point fibers were known independently to be nonparallelograms; the true minimum within the bracket is not proved.

## Exact norm replay

```js
const n=16,NN=3**n,L=3**(n-1),seen=new Uint8Array(NN),a=new Int32Array(n);
function norm(X){
 let n=X.length;if(n===1)return X[0];
 let A=[],B=[];for(let i=0;i<n/2;i++){A.push(X[2*i]);B.push(X[2*i+1])}
 function conv(v){let l=v.length,c=Array(l).fill(0);
  for(let i=0;i<l;i++)for(let j=0;j<l;j++)
   if(i+j<l)c[i+j]+=v[i]*v[j];else c[i+j-l]-=v[i]*v[j];return c}
 let u=conv(A),v=conv(B);for(let i=0;i<u.length;i++)u[i]+=i===0?v[v.length-1]:-v[i-1];
 return norm(u);
}
let norms=new Map(),cnt=0,max=0,maxcode=0,maxcount=0;
for(let code=0;code<NN;code++){
 if(seen[code])continue;let zz=code,orbit=0;
 do{seen[zz]=1;orbit++;zz=3*(zz%L)+2-Math.floor(zz/L)}while(zz!==code);
 let z=code,k=0;for(let i=0;i<n;i++){a[i]=z%3-1;if(a[i])k++;z=Math.floor(z/3)}
 let v=Math.abs(norm(a));
 if(!Number.isSafeInteger(v)||v>k**(n/2)||(!v&&k))throw Error("bound");
 if(v>max){max=v;maxcode=code;maxcount=0}if(v===max)maxcount+=orbit;
 if(v&&!norms.has(v))norms.set(v,code);cnt++;
}
if(cnt!==1345211||norms.size!==47929||max!==2311094272||maxcount!==512)throw Error("census");
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
let hits=new Map();for(let [N,c] of norms){let Q=BigInt(N),v=2n%Q;
 for(let m=0;m<=31;m++){let g=gcd(v+1n,Q);
  if(g>1n&&m>=4){let S=hits.get(m)??new Set();S.add(String(g));hits.set(m,S)}
  v=v*v%Q;
 }}
console.log([...hits].map(([m,S])=>[m,[...S]]));
```

All integer convolutions are exact in Number: the crude maximum intermediate coefficient bounds from 1 through 16,2048,16777216 bound every product and sum below 2^53; in practice the exact final Parseval bound is far smaller.

## Archive transfers

- [Fermat orientation cube linearized](https://github.com/eliottcassidy2000/math/commit/1f7700f730ce025196f7be57101bf23bd428f9d1) gives a precise prime-power chart, rather than equating an orientation index with the digit word; our signed rotation is a different exact group action.
- [October/November root-change rectangle and square-sum factor boundary](https://github.com/eliottcassidy2000/math/commit/8865bb666b3e6cebba43606d47b3c1b4557d522b) distinguishes scalar factor collisions from full marked state. Here whole complementary-factor divisibility, not merely an isolated prime collision, is the required witness.
- [Mixed Fermat six CRT rectangles](https://github.com/eliottcassidy2000/math/commit/d6ec577f3784d603d4b6439ac5d83d4e4c973b36) motivates keeping full compatible named fibers before comparing prime-part capacities; the nonconstant-phase criterion similarly must vary one coordinate while all others stay fixed.

The five-Fermat-prime conjecture remains open. The fixed-orbit criterion and finite norm escape lists explain exactly when these particular common-lift tests encode primality, not why all later Fermat numbers should be composite.
