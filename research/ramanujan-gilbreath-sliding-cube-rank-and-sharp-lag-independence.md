# Exact sliding cube rank and the sharp named-lag independence boundary

The [named cube floor](https://github.com/eliottcassidy2000/math/blob/6faca1e258b64c4a10a01b4c0c61fb35f989b456/research/littlewood-gilbreath-three-cube-prime-odd-budget.md) tests all d-dimensional coordinate faces of the difference of two P-blocks of raw signs, P=2^m. There are two distinct kinds of information: one endpoint can pass every named test of at most 2^(d+1)−1 inputs in the sense of exact uniformity, while *every* cube parity there is even. But forcing the same silence at two consecutive endpoints already produces a specific deterministic pair equality. Here is the full linear rank between those cases.

## The rank after sliding

Encode a parity query by its support polynomial in x over F₂. A face with direction mask T of popcount d and base a disjoint from T uses x^a(1+x)^(P+T). Put y=1+x. For fixed T, expanding x^a=(1+y)^a gives exponents P+T+b with b a submask of a. Since a runs through all submasks of the complement of T, triangular inversion gives exactly those powers individually. Taking all T, the one-endpoint span has y-exponents P+j with 0≤j<P and popcount(j)≥d.

For w consecutive endpoints the shift multipliers 1,x,…,x^(w−1) span 1,y,…,y^(w−1). The exact joint rank is
     
    R = cardinality of the union of [j,j+w−1] over popcount(j)≥d, 0≤j<P.

In particular the all-even event under i.i.d. raw bits has probability 2^(−R), without pretending the sliding endpoints are independent.

For m>d the largest gap between consecutive eligible j is 2^(d−1). For the upper bound, the last address of each aligned interval of length 2^(d−1), except the first interval, already has d−1 low ones and at least one high one, so it is eligible. Before the first eligible address 2^d−1 there is nothing to check, and the first subsequent eligible address is 2^d+2^(d−1)−1, attaining the gap. Hence the union is a full interval **exactly** for w≥2^(d−1); when m=d there is only one eligible j and no gap. At saturation the rank is P+w−2^d. The constraints are precisely the consecutive, even windows of length 2^d in B_i=x_i⊕x_(i+P) (where x_i now denotes a raw bit): their polynomials are translates of (1+x)^P (1+x)^(2^d−1), whose y-span is the full interval just found. Consecutive equal parities imply B repeats with period 2^d while the whole run of checks is defined. For d=3 this recovers [Hardy's sharp four-scan periodicity](https://github.com/eliottcassidy2000/math/blob/ef9c1fb8c9ef975a1b1ea5e01f8b24bc9c155ab9/research/hardy-gilbreath-sliding-cube-scan-sharp-periodicity.md), and the union formula prices all shorter scans too.

## A sharp collapse from 15 named inputs to 2

For one endpoint, the minimum support of a nonzero parity in its span is 2^(d+1). One proof: for any subset of y-powers, the minimum support in their span is exactly the minimum of 2^popcount(e) over its exponents e. At the largest power of two N below or equal to the top exponent, split a combination into A+y^N B, deg(A),deg(B)<N. In x-coordinates its halves are (A+B,B). The weight is at least wt(A) if A is nonzero; if A=0 the weight is twice wt(B). Induction gives the lower bound and a minimum-weight generator attains it. This is the relevant Reed–Muller distance mechanism in elementary Pascal coordinates; see the [geometric-code reference](https://www.cambridge.org/core/books/abs/designs-and-their-codes/standard-geometric-codes/F49DF172F35ECD80BD210D7136C149F2) for the standard affine-flat viewpoint.

The uniform distribution on the orthogonal complement of the query span therefore has exactly uniform marginals on every set of at most 2^(d+1)−1 named raw positions, regardless of lags, while every cube is even with probability one. Indeed a failed marginal would give a nonzero dual parity supported entirely in those positions. No such law is possible at size 2^(d+1) because a single named face is itself a check. In the cubic case this is a sharp separation at 15 versus 16, stronger locally than merely matching short consecutive words. It does not construct a growing prime-like tape.

For every w≥2, the exponent 2P occurs (take j=P−1 and the first shift). Thus the joint parity span has the two-point check (1+x)^(2P)=1+x^(2P). In raw terms: all cubes even implies the total parity of a 2P-window is even, and comparing two consecutive windows forces their two outside bits to agree. No single-bit check can appear since every generator has even weight. So the exact joint dual distance after two or more endpoints is 2. More generally, if a=min(w−1,2P), the first a boundary comparisons are on disjoint pairs. Under any law with exactly fair marginals of order 2b, the probability of w all-even endpoints is at most 2^(−min(a,b)). This is a finite named-sign obstruction in a model; it does not supply a prime correlation estimate or rule out near-zero runs.

Archive contrast: [short normal colours and sparse Pascal pulses](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-normal-colours-sparse-pascal-pulses.md) concerns chronological word frequencies, while the present threshold is about arbitrary named marginals. The [random-sieve cube floor](https://github.com/eliottcassidy2000/math/blob/b871d5132c39f7f62d26f7ca2d575494a5d2a64e/research/gilbreath-granville-named-cubes-and-local-sparse-word-normality.md) goes further in its own model by testing the actual 16-sign statistic.

## Replay

Build the raw translated face checks and compare Gaussian elimination against the exponent union in 442 cases through P=128, also checking the sharp saturation threshold.

```js
function rank(v){let b=[];for(let x of v)while(x){let j=x.toString(2).length-1;if(b[j])x^=b[j];else{b[j]=x;break}}return b.filter(Boolean).length}
function pop(x){let a=0;for(;x;x&=x-1)a++;return a}
let cases=0;
for(let m=1;m<=7;m++)for(let d=1;d<=m;d++){
 const P=2**m,rows=[],J=[];
 for(let t=1;t<P;t++)if(pop(t)===d){
  let face=0n;
  for(let v=t;;v=(v-1)&t){face^=1n<<BigInt(v);if(!v)break}
  for(let a=0;a<P;a++)if(!(a&t)){
   let u=face<<BigInt(a);rows.push(u^(u<<BigInt(P)));
  }
 }
 for(let j=0;j<P;j++)if(pop(j)>=d)J.push(j);
 for(let w=1;w<=Math.min(P+2,18);w++){
  const all=Array.from({length:w},(_,h)=>rows.map(u=>u<<BigInt(h))).flat();
  const U=new Set(J.flatMap(j=>Array.from({length:w},(_,i)=>i+j)));
  let full=U.size===P+w-2**d;
  let wanted=w>=(m===d?1:2**(d-1));
  if(rank(all)!==U.size||full!==wanted)throw Error(JSON.stringify({m,d,w,full,wanted}));
  cases++;
 }
}
console.log({cases});
```
