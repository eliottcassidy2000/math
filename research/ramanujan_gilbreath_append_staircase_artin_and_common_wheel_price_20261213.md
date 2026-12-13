# Artin's primitive roots price a fully fragmented Gilbreath append staircase

The [sharp backward-band construction](https://github.com/eliottcassidy2000/math/commit/da28981f4c4b700a9f012e730c503d81290066eb) gives (2^{k-1}) bands by reflecting one endpoint of a geometric prefix. Its arithmetic completion costs two very different products. To make every marked append **individually** admissible, the exact scale only uses primes for which 2 is primitive. To make the whole **union** admissible, an exponentially longer prime bank is required. These prices are for a named family, not the optimal cap for all prime-admissible prefixes.

## A literal backward staircase with maximally many bands

Take k≥3 and the prefix of normalized gaps
```
(2,1,3,7,…,2^(k−1)−1).
```
Its canonical appended symbols are z=0,…,2^k−2. This is the threshold-zero sharp band example. Its right flank is a₁=2^(k−1)−1 followed by 2^(k−2),…,2,1. Indeed the single reflection changes 0 to 2 about its neighbor 1, preserving the geometric first-difference row. Subsequent folds through powers of two give
```
apex(z) = distance(z, 2 Z)
```
through the canonical interval. To see the induction, reflecting a real input around any even power-of-two center preserves its distance to the odd integers; fold down the nested intervals starting with |z−a₁|, then apply the final fold about 1. The first shift a₁ is odd, so the odd lattice in its coordinate becomes the even lattice in z.

Dilate the raw label offsets by an integer D. In normalized-gap coordinates this takes each x to D(x+1)−1 and multiplies the apex by D. For a fixed tolerance T<D, the canonical sampled appends give apex 0 at even z and D at odd z. On the whole real intermediate interval the tent has equally spaced zeros at D(2j+1)−1, so the integer safe set still has all 2^(k−1) bands: each zero gives a band, and the intervening odd samples are unsafe. The general band bound rules out any extras. For example take T=1 and any D≥2.

## Arithmetic of a single append

Divide all even offsets by two. At D=1, the fixed labels and new label are respectively
```
S={0} ∪ {2^j+1: 1≤j≤k},
L_z=2^k+z+2,      L_z in [2^k+2,2^(k+1)].
```
The fixed labels always miss residue 1 mod every odd prime. A prime p not dividing D can reject an append only if S already hits the other p−1 classes. If 2 is not primitive mod p, its proper subgroup has size at most (p−1)/2, and for p≥5 adding 0 still leaves at least two holes. If 2 is primitive and k≥p−1, precisely one hole remains. If k≤p−3 there are too few labels; and if k=p−2, then 2^((p−1)/2)=−1 has already put 0 among the power labels (the p=3 case is covered by k≥3). This again leaves at least two holes. Thus a rejecting prime is precisely one with p≤k+1 and ord_p(2)=p−1, and it rejects exactly when 2^k+z+1≡0 mod p.

Let A_k be the squarefree product of those odd primitive-root primes. For any D, the chosen append is admissible exactly when
```
gcd(2^k+z+1, A_k/gcd(A_k,D)) = 1.
```
All actual raw offsets are even, so p=2 never rejects. The candidate z range, and separately each parity subrange, has enough entries spaced by 1 or 2 to hit the rejected class at every p in A_k. Hence the least scale making all marked appends admissible, even if only one parity of appends is required, is **A_k**. If the threshold requires D>T, take the least multiple of A_k exceeding T.

Even without paying that entire factor, both types of append can survive. At D=2, choose 2^k+z+1 to be a prime between 2^k and 2^(k+1) for even z, or twice a prime between 2^(k−1) and 2^k for odd z. Bertrand's postulate supplies both choices, and those primes exceed k+1. This gives both safe and unsafe admissible append examples at tolerance one, with the same geometric prefix.

## The price of one common start

The union includes the whole interval [2^k+2,2^(k+1)]. Every odd prime p≤2^k−1 is therefore covered, so must divide the scale. Conversely p>2^k−1 implies p≥2^k+1; residue 2^k is not hit by the union (the only representative in its entire span is the missing integer 2^k). Thus the least scale making the union admissible is **the odd primorial through 2^k−1**. At k=4 the two scales are 15 and 15,015.

An individual tuple asks for a translation avoiding zero separately for that one append. The union asks for a common translation class per prime, not for mutually exclusive labels to be consecutive simultaneously. The two claims are different, as in the [earlier gap-switch register](https://github.com/eliottcassidy2000/math/blob/fbbd09f5475ec4cc19bef12d69e159b67dcfd914/research/ramanujan_gilbreath_local_swap_erasure_and_primorial_alias_register_20261213.md). Under Dickson, each admissible tuple here can be made consecutive on its own CRT progression by assigning a distinct larger divisor to every skipped position. Different appends can require different progressions; no unconditional prime-realization statement is made.

The logarithm of the union price grows as 2^k by the prime number theorem, whereas log A_k=O(k). Moreover unboundedness of A_k is literally Artin's infinitude question for the base 2. [Hooley's conditional theorem](https://www.degruyterbrill.com/document/doi/10.1515/crll.1967.225.209/html), under GRH for the relevant splitting-field zeta functions, gives log A_k asymptotic to the base-2 Artin density times k by partial summation. This connection concerns the arithmetic price of the finite marked staircase, not a proof of Artin or of Gilbreath.

### Equal limiting shares of safe and unsafe options

Write R=A_k/gcd(A_k,D). The number of individually admissible options over the whole interval is (2^k−1)φ(R)/R+O(2^ω(R)) by inclusion–exclusion applied to Y=2^k+z+1. The difference between the numbers for odd and even Y has absolute value at most 2^ω(R), since every divisor of R is odd and consecutive multiples of it alternate parity. For D>T, odd Y corresponds to safe z. These two counts are asymptotically equal **uniformly** in D: φ(R)/R≥1/(k+1) by comparing with the product of (1−1/j) for all j≤k+1, whereas 2^ω(R)≤2^π(k+1)=2^o(k). This is a count of available arithmetic append options, not a prediction that the next prime gap is sampled uniformly among them.

## Replay

4,525 marked cases: direct difference apices, exact rejecting residues on both parity subregisters, and the common union modulus test.

```js
function prime(p){if(p<2)return false;for(let i=2;i*i<=p;i++)if(p%i===0)return false;return true;}
function order2(p){let a=2%p,n=1;while(a!==1){a=a*2%p;n++;}return n;}
function row(k){return [2,...Array.from({length:k-1},(_,i)=>2**(i+1)-1)];}
function apex(a){while(a.length>1)a=a.slice(1).map((x,j)=>Math.abs(x-a[j]));return a[0];}
let checks=0;
for(let k=3;k<=9;k++){
 const w=row(k),N=2**k,S=[0,...w.map((_,i)=>2**(i+1)+1)],U=[...S,...Array.from({length:N-1},(_,i)=>N+2+i)];
 for(let j=0;j<N-1;j++){
  if(apex([...w,j])!==(j&1)||apex([...w,j].map(x=>2*x+1))!==2*(j&1))throw [k,j];
  checks++;
 }
 for(let p=3;p<=2*N+1;p+=2)if(prime(p)){
  if((new Set(U.map(x=>x%p)).size===p)!==(p<=N-1))throw [k,p,"union"];
  if(p>k+2)continue;
  const R=new Set(S.map(x=>x%p)),want=p<=k+1&&order2(p)===p-1;
  let even=false,odd=false;
  for(let j=0;j<N-1;j++){
   const good=new Set([...R,(N+j+2)%p]).size<p;
   if(good===(want&&((N+j+1)%p===0)))throw [k,p,j];
   if(!good){if(j%2)odd=true;else even=true;}
   checks++;
  }
  if(even!==want||odd!==want)throw [k,p,"branches"];
 }
}
console.log(checks);
```
