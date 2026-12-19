# About 93.225% of two-split-prime centers pass the Pollock 27-shell

On the split-center shell Q=27a², let
```
r = (3/π) arcsin(1/√27) = 0.1849300547189… .
```
For centers a=2pq with distinct split rational primes p,q≡1 mod 3, ordered by actual center height a≤X, the limiting **failure** proportion is exactly
```
(1−4r)² = 0.06774556446… .
```
The complementary 93.22544355…% has a packet in this chart. The same limiting result holds if success requires four distinct nonzero tetrahedral terms. This gives a density on the first mixed profile below the [sharp profile-only guarantee](https://github.com/eliottcassidy2000/math/blob/1fcc68ce8865412330db6111014f6674d7008979/research/weil-pollock-hexagonal-27-boundary-sharp-six-half-allocations.md), not a density of all Pollock target integers.

## Exact two-angle classifier

Normalize the 60° angle circle to circumference one. Let x≤y in [0,1/2] be the distances of the two split transfers to zero. Their signed two-factor choices have distances associated to x, y, y−x, and x+y modulo one. A rotation works iff some distance lies strictly between zero and r: zero is the vertical contact and r is the horizontal contact. No nonzero signed product of distinct named prime ratios is a unit, by unique factorization, so an exact zero in these four distances cannot occur for distinct primes.

The failure test simplifies to
```
x≥r and y−x≥r.
```
These conditions imply y≥r and x+y≤1−r since y≤1/2; consequently no additional sum constraint is needed. The sorted failure triangle has side length 1/2−2r. Counting both orderings and dividing by the area 1/4 of the entire square gives (1−4r)².

## From angle area to centers ordered by 2pq

Use the classical prime-ideal theorem in sectors for imaginary quadratic fields (Kubilyus's sector form as stated in [Dias, Theorem 1](https://arxiv.org/pdf/1404.6271#page=3)). In the Eisenstein ring it gives uniform generator angles modulo the six units. Inert prime ideals have norm equal to a square and contribute negligibly. Each split rational prime contributes two conjugate prime ideals; folding the doubled angle, i.e. the argument of π/conjugate(π), identifies the pair and preserves uniformity on [0,1/2]. Thus for any interval I, the count of split rational primes up to Z with folded angle in I is asymptotic to d_I Z/log Z, where d_I=|I| (half the total rational-prime density, times the interval's fraction of [0,1/2]).

The product cutoff does not assume independent prime events. Put Y=X/2; first choose the smaller prime p≤√Y. For two angle intervals I,J the ordered count (smaller angle in I, larger angle in J, where “smaller” refers to the primes) is
```
Σ_(p≤√Y, angle in I) [π_J(Y/p) − π_J(p)]
   ~ d_I d_J Y log log Y / log Y.
```
The sector error is uniform in Y/p≥√Y. The sum of the subtracted terms is O(Y/log²Y). Replacing log(Y/p) by log Y in the first main term incurs O(Y/log Y), since Σ_(p≤√Y) (log p)/p=O(log Y). Partial summation gives Σ_(p≤√Y, angle in I)1/p ~ d_I log log Y. Therefore the joint limiting distribution is the product of the normalized uniform measures, including under the cutoff pq≤Y. The boundary of the failure triangle has area zero, so rectangle approximation yields the exact limiting proportion.

The geometric success condition gives positive shifted indices. A cross-pair equality would solve 4t²±12t−15=0 for rational t=|x_coordinate|/a, and is impossible. The small positive index on the wide side cannot be 1 by the modulo-9 norm test. On the narrow side, successes whose angular distance is bounded away from r have an index growing linearly with a. The excluded angular strip near r has vanishing area as its thickness tends to zero, by the same interval/rectangle limit. This proves that asking for nonzero tetrahedral terms changes no density.

## The one-prime subthreshold profiles

For centers a=2p^e (or 2 times p^e and a factor containing no other split primes), all distances come from jx modulo one, 1≤j≤e. Because 1/6<r<1/5, the exact failure sets and their limiting proportions for p≤Z are:
```
e   folded angle x that fails                         limiting failure
1   [r, 1/2]                                          1−2r
2   [r, (1−r)/2]                                      1−3r
3   [r,(1−r)/3] ∪ [(1+r)/3,(1−r)/2]                   1−13r/3
4   [r,(1−r)/4] ∪ [(1+r)/3,(1−r)/2]                   (5/6)(1−5r)
```
Intersect the requirement jx mod one ∈[r,1−r] for j from 1 to e; exact nonzero transfer angles cannot become vertical by unique factorization. At e≥5 the interval is empty by the six-angle bound. For a finite cross-check, among the 80 split primes below 1000 the failure counts at e=1,2,3,4 are 53,39,18,8. Among the 3160 unordered distinct pairs below 1000 exactly 214 fail. Those are separate finite rectangular-cutoff counts, not the asymptotic proof.

The [mixed 49/91 chart](https://github.com/eliottcassidy2000/math/blob/ad5e57ee3333d303d5bb5567c6992a6733f2dfc1/research/pollock-split-prime-hexagonal-positivity-49-91.md) uses named factor directions, the [hexagonal Pythagorean phase diagram](https://github.com/eliottcassidy2000/math/blob/main/research/hadamard-pollock-pythagorean-hexagonal-orientation-phase-diagram.md) retains the interval rather than the norm alone, and the [divisor-shore atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/antipodal-floor-carry-to-tagged-divisor-shores.md) highlights why forgetting names can lose the relevant mark. Here the decisive jointly marked object is the single triangular region between two fold angles.

```js

function primes(B){return Array.from({length:B-1},(_,i)=>i+2).filter(p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;});}
function splitter(p){
 for(let y=1;3*y*y<4*p;y++){const x=Math.sqrt(4*p-3*y*y);if(Number.isInteger(x)&&x>0&&x%2===y%2)return [BigInt(x),BigInt(y)];}
 throw Error(p);
}
function probe(pe){
 const a=2n*pe.reduce((z,[p,v])=>z*BigInt(p)**BigInt(v),1n);
 let reps=[[0n,3n*a]];
 for(const [p,e] of pe){
  const pp=4n*BigInt(p),[x,y]=splitter(p),c=x*x-3n*y*y,d=2n*x*y, out=[];
  for(const [u,v] of reps)for(let j=-e;j<=e;j++){
   let [s,t]=[u,v];const z=j<0?-d:d;
   for(let k=0;k<Math.abs(j);k++){
    const n=c*s-3n*z*t,w=z*s+c*t;
    if(n%pp||w%pp)throw Error("nonintegral");
    [s,t]=[n/pp,w/pp];
   }out.push([s,t]);
  }reps=out;
 }
 const abs=x=>x<0n?-x:x, hits=new Set();
 for(let z of reps)for(let i=0;i<6;i++){
  const [x,y]=z;if(x*x+3n*y*y!==27n*a*a)throw Error("norm");
  if(abs(x)<a&&abs(y)<3n*a)hits.add([abs(x),abs(y)].join());
  if((x-y)%2n)throw Error("parity");z=[(x-3n*y)/2n,(x+y)/2n];
 }
 return {a:String(a),hits:[...hits]};
}

const S=primes(1000).filter(p=>p%3===1);
const one=[1,2,3,4].map(e=>S.filter(p=>!probe([[p,e]]).hits.length).length);
let pairs=0,fail=0;
for(let i=0;i<S.length;i++)for(let j=i+1;j<S.length;j++){pairs++;fail+=!probe([[S[i],1],[S[j],1]]).hits.length;}
if(String([S.length,one,pairs,fail])!=="80,53,39,18,8,3160,214")throw Error("finite check");

```
