# Squared pair energy is an exact sparse height readout

[Euler's shared-driver pair energy](https://github.com/eliottcassidy2000/abstract-structures/blob/8c7e147eccf1e92acd46c5725fb69f24b374c386/cards/marked-ray-escape/gilbreath-shared-driver-pair-energy.md) retains distances spent by all pairs at a fold. Replace distance by *squared* distance. The two tails then separate into one product, and one signed first-moment anchor inverts the product exactly.

Let X be a finite batch of n labeled integer heights, with total s known. Put E(X)=sum over i<j of (x_i−x_j)^2. At independent copies of this same batch, query the drop L(b)=E(X)−E(|X−b|). Let A(b)=sum (b−x_i)_+, B(b)=sum (x_i−b)_+. Pairs on the same side spend zero; an opposite pair with distances u,v spends (u+v)^2−(u−v)^2=4uv. Hence L(b)=4A(b)B(b). Since A−B=nb−s,
```
H(b) = A(b)+B(b) = sqrt((nb−s)^2 + L(b)).
```
Choose the nonnegative square root. The exact number of labels at integer height b is (H(b−1)−2H(b)+H(b+1))/2. This includes duplicates, whether or not they were already merged by earlier shared folds.

The anchor matters: the batches (0,0,1) and (0,1,1) have the same n, same initial energy, and the same drop at *every real driver*, but different sums and different height histograms. Indeed below 0 and above 1 both drops are zero; between 0 and 1 both drops are 8b(1−b). A signed first moment resolves this ambiguity. With exact s and n, even corrupted drop readings with absolute error strictly less than 2 can be decoded: H is an integer congruent to nb−s modulo 2, and consecutive nonnegative squares of the prescribed parity are at least 4 apart.

## Sparse search

Suppose the height range is an integer interval [a,b] of width W=b−a+1 and there are k distinct occupied sites. On [a−1,b+1], H is convex and affine exactly where no occupied site lies in the interior. Start with its known outside values (from n,s). Query an integer interior midpoint of a nonunit interval. If it is on the endpoint chord, H is affine on the entire interval by convexity. Otherwise split the interval and recurse, caching endpoints. The integral endpoint slopes of the resulting pieces give the full height multiset, including the masses at split points. At each depth only intervals with an interior occupied knot need split; there are at most k such intervals, and each tests at most two child midpoints. Summing min(2^j,2k) over dyadic depths gives **O(k(1+log((W+1)/k)))** queries. This bound counts new driver readings, not the cost of applying a fold to the batch. If only post-fold energy readings are supplied, one outside-range read gives the initial energy for all subsequent drop computations.

The [programmable integer driver](https://github.com/eliottcassidy2000/math/blob/5ddb1e3b6eb3b3ba613119dbd764510cea3f16c1/research/gilbreath_programmable_driver_pascal_observability_and_depth_nine_20261214.md) can implement each independent query by appending to a copy of a fixed right tape. It does not justify programming the next actual prime. This result reconstructs current heights and multiplicities, not seed labels or a full thought history after mergers; the [Laurent roster](https://github.com/eliottcassidy2000/math/blob/ac4b7906b3025eaf48b2f4c6bf93554b4260b249/research/gilbreath_laurent_provenance_shared_fold_20261214.md) is a separate stronger read for labels.

## Archive transfers

[Newton gluing on dependent charts](https://github.com/eliottcassidy2000/math/blob/8a2998c7ccc330676ee8535ab6ace5368f85ea2a/research/frobenius_simultaneous_dependent_chambers_newton_gluing_20261214.md) suggests finite differences of the transported record; [scalar Fourier versus Toeplitz](https://github.com/eliottcassidy2000/math/blob/1dd0a66d0941699a64da615d1c560a79a2779d14/01-canon/theorems/THM-2117-scalar-fourier-insufficiency-and-full-toeplitz-separation.md) warns that one unanchored scalar cannot substitute for a family of relational reads; [the hexagonal covering clearance](https://github.com/eliottcassidy2000/math/blob/d01811f37d5567bc00c7d320541b5b939fb9a740/07-reflections/the-covering-min-is-a-slow-fast-balance-in-the-hexagonal-lattice-opus-S253.md) suggests checking affine regions before subdividing. This is not about estimates on the prime wall.

## Finite check

The direct replay checks 335,916 batch/threshold cases.
```js
const B=[0,1,2,3,4,5], energy=X=>X.reduce((s,x,i)=>s+X.slice(0,i).reduce((t,y)=>t+(x-y)**2,0),0);let tested=0;
for(let k=1;k<=6;k++)for(let w=0;w<B.length**k;w++){
 const X=Array.from({length:k},(_,i)=>B[Math.floor(w/B.length**i)%B.length]), S=X.reduce((a,b)=>a+b,0);
 const H=b=>Math.sqrt((k*b-S)**2+energy(X)-energy(X.map(x=>Math.abs(x-b))));
 for(let b=0;b<=B.at(-1);b++){const m=(H(b-1)-2*H(b)+H(b+1))/2;if(m!==X.filter(x=>x===b).length)throw Error([X,b,m]);tested++;}
}console.log(tested);
```
