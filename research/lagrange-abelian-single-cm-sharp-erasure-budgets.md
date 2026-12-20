# Exact abelian trace-lane erasure budgets with one rational CM subfield

Start from [Riemann's binary stabilizer criterion](https://github.com/eliottcassidy2000/math/blob/e6b7aade723f12e8645337e671cfcc4d9fec81a3/research/riemann-abelian-elliptic-trace-binary-stabilizers.md). Let the finite abelian extension L/Q have exactly one imaginary quadratic subfield K that can occur as geometric CM for a rational elliptic curve. Put A=Gal(L/Q), B=Gal(L/K), k=dim_F2 B/B², and c=|A²|. Count distinct Frobenius classes of A as lanes; several lanes can project to one binary vector. Survival after e erasures means that any e distinct lanes may be removed and the exact cofinite trace streams of the remaining lanes still identify rational isogeny classes. No finite rank procedure is claimed.

**The split and nonsplit costs decouple.** For k≥1 let L_c(k,d) be the shortest length of a binary linear code of dimension k and distance at least d whose generator matrix repeats each nonzero column at most c times. If there is no such code take the length to be infinite. Then the minimum number of lanes is
```
(e+1) + L_c(k,e+1),
```
provided the nonsplit half has at least e+1 lanes. For k=0 the answer is 2(e+1) if c≥e+1, otherwise impossible. If c≥e+1 the capacity restriction in L_c disappears.

## Proof of the separation

Complex conjugation acts nontrivially on the imaginary K and has order two. Thus A=B×<conjugation>, A²=B², and the split lanes in the quotient are the k-dimensional zero side. To pass the criterion after arbitrary erasures, at least one nonsplit lane must remain, so at least e+1 nonsplit lanes are required. The split lanes must themselves span B/B² after the same erasures. Put their projected vectors as columns in a k-row matrix. The spanning condition after deletion holds exactly when every nonzero combination of rows has weight at least e+1; a smaller support can be erased entirely. When k>0 this also guarantees that at least one split lane survives. Each binary column has exactly c distinct lifts; a zero column is never needed for k>0. For k=0 both binary halves instead must remain nonempty. Any surviving nonsplit lane and the surviving split span give the full required quotient, so there is no additional joint condition. Each half has c·2^k physical lanes.

If an unrestricted shortest code repeats a nonzero column more than e+1 times, deleting one of those copies preserves the distance: a word that uses it still has at least e+1 copies, and all other words are unaffected. Full rank stays. Thus an unrestricted optimum already respects capacity whenever c≥e+1.

## Closed minima through three erasures

For k≥3 these formulas hold even at c=1, with every split column distinct:
```
e=1: k+3 total lanes.
e=2: k+m+3 total lanes, m least with k+m ≤ 2^m−1.
e=3: k+m+4 total lanes, m least with k+m ≤ 2^(m−1).
```
For one erasure use a split basis followed by its all-ones sum; the bound follows since a dimension-k distance-two code needs at least k+1 positions.

For two or three erasures write n=k+m for the split length, and use a full-rank m-row parity check H. Distance at least three is equivalent to nonzero distinct check columns. Distance at least four additionally forbids a zero sum of three distinct columns. A sum-free set S of nonzero columns has size at most 2^(m−1): for any a in S, the translate a+S is disjoint from S. These give the stated lower bounds. To make the *generator* columns nonzero and distinct as well, it is enough that every nonzero row combination of H has weight at least three. Equivalently each linear hyperplane misses at least three of its named check columns. This is a second, different condition from distance in the split code.

- For two erasures, minimal m gives n≥2^(m−1)+1. If n≥2^(m−1)+2, any n distinct nonzero check points work: there are only 2^(m−1)−1 inside a hyperplane. At equality n=2^(m−1)+1, take the whole affine half with first bit one, plus one nonzero point of the zero half. For k≥3 this boundary case has m≥4. Every other hyperplane meets the affine half in 2^(m−2) points and adds at most the extra point, so still misses at least three. The check spans its m-dimensional space.
- For three erasures, place all n columns inside an affine half C, of size 2^(m−1). They are automatically sum-free. Minimal m gives n≥2^(m−2)+2. If n≥2^(m−2)+3, every nonparallel hyperplane misses at least three. At equality n=2^(m−2)+2, choose the complement of S *inside C* to contain an affine basis of C; there is room because 2^(m−2)−2≥m for m≥5. The equality case with k≥3 indeed has m≥5. Now S contains no affine hyperplane of C: otherwise its complement is contained in the opposite half and cannot span C affinely. Hence any nonparallel hyperplane misses at least three. In either case S occupies more than half of C, so the check has full rank.

The low ranks record why the multiplicity of physical lifts matters. At k=1 the sole useful split direction needs e+1 copies, hence exactly 2(e+1) lanes if c≥e+1, otherwise impossible. At k=2 a one-erasure bank needs five lanes at any c. For two or three erasures the minima are eight and ten, respectively, provided c≥2; both are impossible at c=1. Indeed the three useful split directions with multiplicities a,b,d give nonzero row weights a+b,a+d,b+d. Requiring each at least e+1 gives the sharp split multisets (2,2,1) and (2,2,2), respectively. At zero erasures the same separation criterion gives k+1 lanes for k≥1 and two for k=0.

These are one-CM optima and do not assert the same budgets when several stabilizers must survive jointly, as in the [nine-CM two-erasure result](https://github.com/eliottcassidy2000/math/commit/e39b351425036b5448fe0de39c423c1eb3dc76b8). Both conditions on the split code concern identifying an exact infinite trace stream, not a hardness test.

## Small exact checks

The code constructs qualifying checks for the two- and three-erasure formulas at k=3,…,32 and tests their row weights and column conditions. The derivations above give the all-k lower and upper bounds.

```js
function checkCode(k,e){
 let m=1;while(k+m>(e===2?2**m-1:2**(m-1)))m++;const n=k+m,h=2**(m-1),q=h/2;
 let H;
 if(e===2){H=n===h+1?[...Array.from({length:h},(_,i)=>h+i),1]:Array.from({length:n},(_,i)=>i+1);}
 else if(n===q+2){
  const comp=new Set([0,...Array.from({length:m-1},(_,i)=>2**i)]);
  for(let x=0;comp.size<h-n;x++)comp.add(x);
  if(comp.size!==h-n)throw Error("complement");
  H=Array.from({length:h},(_,x)=>x).filter(x=>!comp.has(x)).map(x=>h+x);
 }else H=Array.from({length:n},(_,x)=>h+x);
 if(H.length!==n||new Set(H).size!==n||H.some(x=>!x))throw Error("length");
 let min=n;for(let a=1;a<2**m;a++){let w=0;for(const b of H){let x=a&b,p=0;while(x){p^=1;x&=x-1;}w+=p;}min=Math.min(min,w);}
 if(min<3)throw Error("dual");if(e===3){const set=new Set(H);for(const a of H)for(const b of H)if(set.has(a^b))throw Error("triangle");}
 return [k,e,n,n+e+1,min];
}
for(let k=3;k<=32;k++)for(const e of [2,3])console.log(checkCode(k,e));
```
