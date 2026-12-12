# A binary anchor halves the logarithmic size of a panel reconstruction board

[Hardy's coprime-alphabet formula](https://github.com/eliottcassidy2000/math/commit/c5455700808c62542705060917b13d2aadb3157a) recovers a complex by giving each coordinate a binary boundary mask. One coordinate can instead use a **two-letter alphabet**, despite its face weight being 1 and colliding with the empty face weight. Its own mask diagnoses exactly the carries in every other mask.

For d≥2, take coordinate sizes

    q_0=2;    q_j=2^(2^(j−1))+1,   1≤j≤d−1.

The **order alone** of the integral gluing group then recovers every labeled downward-closed panel complex with all singleton panels present. The construction works for every d, without assuming any further Fermat numbers are prime: Fermat numbers are pairwise coprime because each is two more than the product of all earlier ones. This board has 2(2^(2^(d−1))−1) points, rather than 2^(2^d)−1 for d Fermat alphabets. With d=5 it uses 131,070 points instead of 4,294,967,295.

## Derivation

For known pairwise coprime sizes the gluing primary factors give the weighted counts

    m_j = Σ_(nonempty F not containing j) w(F)(1_Δ(F)−1_Δ(F+j)),
    w(F)=∏_(i∈F)(q_i−1).

Only the order is needed to extract m_j: one can divide it by q_j repeatedly until it is no longer divisible. This needs neither factoring individual Fermat numbers nor measuring a Smith list.

Let A be a mask on the d−1 other coordinates, and let x(A)=1_Δ(A), y(A)=1_Δ(A+0). Their difference b(A)=x(A)−y(A) is 0 or 1. The all-singleton assumption gives b(empty)=0. The anchor count m_0 is exactly the binary mask of b, because every nonempty A has w(A)=2^(binary index(A)). Therefore b is known immediately. The remaining observed m_j mix the two layers, because w(A+0)=w(A). For j≠0, define

    h_j=Σ_(A not containing j) w(A)(x(A)−x(A+j)),
    t_j=Σ_(A not containing j) w(A)(b(A)−b(A+j)).

Terms with A=empty are allowed here. In h_j the term is zero since the deletion layer contains all singletons. Splitting the original m_j into its faces with and without 0 gives exactly m_j=2h_j−t_j. Thus h_j=(m_j+t_j)/2 is known. No carry ambiguity remains: each h_j is now Hardy's original Fermat boundary mask on the deletion layer x. Decode those masks, take the downward closure of their indicated faces to recover x (if all are zero, x is full), then recover the anchor layer as y=x−b.

The same calculation works with a coprime anchor q_0>2 as m_j=q_0 h_j−(q_0−1)t_j. Two letters are sufficient and smallest. The distinction is between a weighted count that merges two fiber layers and the auxiliary coordinate that exactly identifies the lost difference.

## What is optimal, and what remains open

Within the subclass where the anchor itself must read b as a binary bitmask using nonanchor sizes 2^e+1, the displayed board is optimal. Indeed every nonempty A can be the only blocked face of the anchor: take x to contain the downward closure of A and all singletons, and remove only the maximal face A to get y. So nonempty subset sums of the e's must all be distinct, and positive e's make the empty sum distinct too. Their maximum is at least 2^(d−1)−1. If the maximum equals that bound, the sorted e's must be 1,2,4,...: the subset sums must fill the interval starting at zero, and each next exponent is forced by its first missing integer. If the maximum is larger, even the product of the powers 2^e is already ≥2^(2^(d−1)), larger than the Fermat product 2^(2^(d−1))−1. This is a scoped optimum, not a minimum over all possible coprime alphabet schemes.

A general information bound for any one-board coprime scheme is log₂(N)≥binom(d,floor(d/2))/(d−1), for d≥4. Vary the faces of size floor(d/2) arbitrarily, include all smaller faces and no larger ones. This gives 2^binom(d,floor(d/2)) complexes with all singletons. For board size N, the coordinate count m_j has at most N/q_j possible values, since its weights sum to at most N/q_j−1. Thus the order has at most N^(d−1) possible encodings. This still leaves a gap between the binary-anchor size and the best conceivable coprime encoding. No conjecture about Fermat primes or ordinal partition properties is involved.

## Three old comparisons

- [Spring summand graph and Zeckendorf comparison](https://github.com/eliottcassidy2000/math/commit/892678d380afefece009d99b39445e2add9cb201): uniqueness of a numerical representation depends on which summands may be used; here the correction reduces a two-layer carry to ordinary binary without needing Zeckendorf.
- [Summer named-support anchor energy](https://github.com/eliottcassidy2000/math/commit/e92ba90585633399a62cfdc17dd98453692b69a1): a scalar collapse can hide signed support data. Here one measured difference b recovers what the summed masks forget.
- [Autumn alignment masks and signed-zero boundary](https://github.com/eliottcassidy2000/math/commit/1bd2f476fa04ecc43753c18fe59bd95c2361458f): a distinguished mask corrects a raw numerical coincidence. Here the correction is a binary reconstruction identity rather than a valuation-profile pattern.

## Exact replay

The following checks all 7,019 labeled complexes containing the singleton faces in dimensions 2–5 using exact integer weights. It does not build the large boards; the group-order-to-count identity is the coprime theorem cited above.

```js
function test(d){
 const n=1<<(d-1),faces=2*n-1;
 const w=Array.from({length:n},(_,i)=>1n<<BigInt(i));
 const F=Array(faces+1).fill(0);F[0]=1;
 function run(){
  const m=Array(d).fill(0n);
  for(let j=0;j<d;j++)for(let f=1;f<=faces;f++)
   if(!(f>>j&1)&&F[f]&&!F[f|(1<<j)])m[j]+=w[f>>1];
  const b=Array.from({length:n},(_,a)=>Number(m[0]>>BigInt(a)&1n));
  const layer=new Set([0]);
  for(let j=1;j<d;j++){
   let correction=0n;
   for(let a=0;a<n;a++)if(!(a>>(j-1)&1)){
    correction+=BigInt(b[a]-b[a|(1<<(j-1))])*w[a];
   }
   const x=m[j]+correction;if(x<0n||x&1n)throw Error('carry');
   const g=x/2n;
   for(let a=1;a<n;a++)if(g>>BigInt(a)&1n){
    if(a>>(j-1)&1)throw Error('tag');
    for(let h=a;h;h=(h-1)&a)layer.add(h);
   }
  }
  const full=layer.size===1;
  for(let a=0;a<n;a++){
   const s=+(full||layer.has(a));
   if(F[2*a]!==s||F[2*a+1]!==s-b[a])throw Error([d,a]);
  }
 }
 let count=0;
 function scan(a){
  if(a===faces+1){run();count++;return;}
  const single=(a&(a-1))===0;
  if(!single){F[a]=0;scan(a+1);}
  for(let j=0;j<d;j++)if((a>>j&1)&&!F[a^(1<<j)])return;
  F[a]=1;scan(a+1);
 }
 scan(1);return count;
}
const result=[2,3,4,5].map(test);
if(result.join()!=='2,9,114,6894')throw Error(result);
console.log(result);
```
