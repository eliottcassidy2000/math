# The no-111 Collatz bottleneck has exact exponent 0.3591939955…

Let T_s(x)=x/2 for even x, and (3x+s)/2 for odd x, s in {−1,+1}, on positive integers. The parity-cylinder/affine correspondence is classical (see [Lagarias, §2](https://web.williams.edu/Mathematics/sjmiller/public_html/372Fa15/addcomments/Lagarias_3x%2B1AndItsGeneralizations.pdf#page=5)). A quick proof of the cylinder bijection: the two lifts of a length-k residue differ by 2^k, so their iterates at time k differ by an odd power of 3, giving opposite next parity bits.

The [ternary Young-boundary atlas](https://github.com/eliottcassidy2000/math/blob/8dda9c4459a18777ad9e6c487c7ba9c1602c8660/research/collatz-first-triple-versus-descent-ternary-young-boundary.md) separates first descent from first occurrence of 111, using completed blocks 0, 10, 110. The [signed occupancy recursion](https://github.com/eliottcassidy2000/math/blob/f424d5cdf976e4ae06a9d949f4a7812c0aaeab7d/research/collatz-recursive-occupancy-entropy-threshold.md) gives exponent H₂(log₃2)=0.9499555… without a word restriction. Charging the three blocks while retaining their time lengths yields a substantially smaller exponent before any triple, with an exact exponential rate at the address level.

## Counting the addresses

Write α=log₃2 and f(z)=1+z+z². Let z>1 solve z f'(z)/f(z)=α/(1−α), so z≈3.937184597. Set
```
θ = (1−α) log₂ f(z) − α log₂ z = 0.35919399558…
```

For a length-n word with k ones, its n−k zeros delimit n−k+1 odd runs. Excluding 111 means each run's size belongs to {0,1,2}. The exact count is [u^k] f(u)^(n−k+1). At the positive tilt z, this equals f(z)^(n−k+1) z^(−k) times the probability that the sum of n−k+1 independent digits with probabilities proportional to (1,z,z²) is k. The maximum point probability is O(1/√(n−k+1)): Fourier inversion bounds it by the integral of |φ(t)|^(n−k+1), which is Gaussian-scale near 0 (positive variance) and exponentially small away from 0 (support 0,1,2). For k≥αn−C with any fixed C, all feasible words have n−k+1≥n/3, and the exponential factor decreases geometrically with k by 1/(z f(z)). Hence the total is O(2^(θn)/√n), with constant depending on C.

This exponent is **sharp even if every prefix multiplier must be at least one**, not just the final multiplier. Choose k=ceil(αn), restrict words to end in zero, and use m=n−k slots rather than m+1. Take the multinomial vector of digit counts within O(1) of m(1,z,z²)/f(z), chosen to have sum m and digit sum k (round the count of digit 2, then solve for counts of digits 1 and 0); Stirling gives at least c 2^(θn)/n words. Each consists of m complete blocks. Give a block with b odds weight b log 3−(b+1) log 2. Their total is positive. Rotate at a minimum of the cyclic partial sums so that every completed-block sum is nonnegative. The inside of a block only adds odd steps before its final even step, so all intermediate prefix sums are also nonnegative. At most m rotations can map to the same word. This gives Ω(2^(θn)/n²) distinct prefix-safe parity cylinders. A concurrent [independent prefix-count result](https://github.com/eliottcassidy2000/math/blob/4a19181a4058de04edf17577e92d1ec3fcb3340f/research/fermat-collatz-no-111-nondescending-lift-sharp-growth.md) sharpens the prefactor to Θ(2^(θn)/n^(3/2)). Our separate use of the terminal-threshold count below is to bound occupancy of one actual orbit and to allow sparse triples.

In the plus map the affine offsets are nonnegative, so every such cylinder survives without height dropping below the seed until n. Conversely a strictly contracting prefix forces descent for all sufficiently large integers on its cylinder. Thus the exponent is exact for robust finite pre-triple certificates of **no** descent. It does not construct one positive seed realizing those choices forever.

## Consequence for one actual orbit (if it avoids triples)

On any set closed under T_s where T_s is injective and each future word avoids 111, let F(X) count points ≤X. This includes an injective forward tail avoiding 111 and a primitive cycle with cyclic 111 excluded. With n=floor(log₂ X), parity words with at most αn−2 odds have slope ≤1/9. The absolute affine correction is at most (3/2)^n, so their destinations lie below X/2 for sufficiently large X. Injectivity and closure charge them to F(X/2). Each remaining permitted address occurs at most twice below X, giving
```
F(X) ≤ F(X/2) + O(X^θ/√log X).
```
Summing dyadically gives the same upper bound for F(X) alone. In particular an infinite injective triple-free tail must satisfy x_j > j^(1/θ) (log j)^η on a density-one set of times, for every η<1/(2θ). This uses F only, not an assumption of random residues. Here 1/θ≈2.78401. It remains possible for a hypothetical escaping orbit to grow this rapidly; the result is a necessary condition, not a first-drop proof.

The method tolerates a small number of triples. Charge an overlapping 111 by one unit for each excess odd letter beyond the second in its run. The tilted run sum is g(z,t)=1+z+z²/(1−zt). With any fixed z>1, 0<t<1/z, and at most δn+O(1) charged occurrences in every window, the preceding high-word estimate gives exponent
```
(1−α) log₂ g(z,t) − α log₂ z − δ log₂ t.
```
Indeed weight each run by z^(its length) t^(its charge), bound eligible coefficients by t^(−δn−O(1)), and apply the same point-probability bound to the length distribution at fixed z,t. The number of zeros is still linear in n, since k≤2(n−k+1)+δn+O(1). For δ=1/32, z=3, t=1/16 this exponent is 0.569641 (rounded up), with the same occupancy recursion. A global average from one seed is not the needed uniform window condition.

## Small exact replay

This checks the ternary slot coefficient, final-versus-prefix distinction, and the many-to-one rotation count on every binary word through length 17.

```js
const exact=[];
for(let n=1;n<=17;n++){let final=0,all=0,rot=0;
 const p3=Array.from({length:n+1},(_,j)=>3**j),p2=Array.from({length:n+1},(_,j)=>2**j);
 for(let w=0;w<2**n;w++){
   let count=0,safe=true,r=0,ok=true;
   for(let j=0;j<n;j++){const b=(w>>j)&1;count+=b;r=b?r+1:0;if(r===3){ok=false;break;}if(p3[count]<p2[j+1])safe=false;}
   if(ok&&p3[count]>=p2[n]){final++;if(safe)all++;if((w>>(n-1)&1)===0)rot++;}
 }
 const R=[[1n]];
 for(let m=1;m<=n+1;m++){const a=Array(2*m+1).fill(0n);R[m-1].forEach((v,k)=>{a[k]+=v;a[k+1]+=v;a[k+2]+=v});R.push(a);}
 let A=0n,B=0n;for(let k=0;k<=n;k++)if(p3[k]>=p2[n]){A+=R[n-k+1][k]??0n;B+=R[n-k][k]??0n;}
 if(BigInt(final)!==A||BigInt(rot)!==B||(B>0n&&all*n<rot))throw Error("count "+n);
 exact.push([n,final,all,rot]);
}
console.log(exact);
```
