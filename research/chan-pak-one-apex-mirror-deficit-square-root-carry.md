# One-apex mirror deficits: exact binary gap, square-root address, and height steering

Extends [Euler's exact Mersenne construction](https://github.com/eliottcassidy2000/math/blob/979602df50b00b7eb8920d9eac05027276c84b4a/research/euler-chan-pak-one-apex-mersenne-height.md) to arbitrary symmetric sets of marks, rather than a single pair. The entire family has an exact increasing binary register and a digit-dependent quadratic formula.

Let Q(b)=Σ_(i<j) b_i(1−b_j) w(j−i), w(d)=2^max(0,d−2), and H=1+2Q. Start with chain length n, leading 1 at zero, all later entries zero. Choose extra marks in [2,n−2], closed under i↦n−i. Each compensating pair cancels its linear correction to the baseline. The exact height is
```
H = 2^(n−1)+1 − 2 D(A),
D(A)= Σ_(i<j in A) w(j−i),
```
where A is the extra marked set. An optional central index (when n even) also has zero linear correction. This follows by linearizing the added bits at the all-zero tail, then subtracting the mutual pair inversions; all terms including leading1 have already been accounted for.

## 1. Half-integer mirror: exact binary gap

Take n odd, so extra symmetric positions are at half-integer distances 1/2,3/2,... from the center. Label pairs by a=0,1,2,..., where radius is a+1/2. Encode a choice of pairs by integer x=Σ b_a 2^a. Translation of all marks does not change D, so D(x) is independent of n as long as the pair window fits.

Let b=ν2(x+1) and u=floor(x/2^(b+1)) be the common high prefix when incrementing x. Then
```
D(x+1)−D(x)=1+3u+(u mod2).
```
In particular this map is **strictly increasing**: all 2^r marked symmetric configurations have distinct exact Hamilton deficits at a fixed length.

Proof: incrementing x replaces all pairs below b by pair b and leaves all greater radii unchanged. Full inner marks occupy a contiguous interval of length 2b, with D=2^(2b−1)−1 for b≥1 (sum of all pair weights in a length-s interval is 2^(s−1)−1). Pair b alone has weight 2^(2b−1), so inner change is one. For b=0 the adjacent pair has weight1 and the old set is empty, again change one.

A common outer pair at radius a+1/2, a>b, sees pair c<a with weight
```
K(a,c)=2[w(a−c)+w(a+c+1)].
```
For c≤b this agrees with 2^(a−1)(2^(−c)+2^(c+1)) except a=b+1,c=b, where adjacency adds one. Hence
```
K(a,b)−Σ_{c<b} K(a,c) = 3·2^(a−b−1) + [a=b+1].
```
Summing the chosen outer bits produces exactly 3u+(u mod2). This proves the gap formula and the integral injectivity without enumerating palindromes.

## 2. Exact quadratic plus digital correction

The increment law immediately gives the two recursions
```
D(2u)   = D(u)+(3u²−(u mod2))/2,
D(2u+1) = D(2u)+1+3u+(u mod2).
```
Indeed the even→odd increment at 2u uses high prefix u, and the following odd→even increment is the increment at u. Sum over u.

Define E(x)=D(x)−floor(x²/2). Then the correction is a simple two-state recursion
```
E(0)=0,
E(2u)=E(u)−(u mod2),
E(2u+1)=E(u)+u+1.
```
Thus the mirror height is an actual quadratic carrier with a marked carry correction. It can be inverted in O(r²) bit steps for the 2^r configurations: binary search on D(x), evaluating the recurrence in O(r). No search over root or tournament labels is needed. For example D(0..7)=0,1,2,7,8,15,20,31, producing the exact power-of-two Mersenne deficit family at x=1.

For n=2m+1 the valid r=m−1 pair positions form a complete binary register of 2^r distinct deficits, ranging from0 to2^(2r−1)−1. Thus they occupy the exact window
```
2^(n−1)+1−2D(x),  0≤x<2^(m−1),
```
with the highest and lowest endpoints attained. Since E(x)=O(x+log x) by unrolling the recurrence, D(x)/4^r differs from (x/2^r)^2/2 by O(2^(-r)), uniformly. The normalized deficit distribution of a uniformly random pair mask converges to the square of a uniform [0,1] address (divided by2). This is a literal square-root coordinate for the arithmetic mirror family, not only an analogy to √2 splitting.

## 3. Integer-centered mirror

When n even the pair radii are integers1,2,..., with one optional radius-zero singleton. Encode that singleton as the least bit, then pair a≥1 as bit a. For an increment with carry b≥1, the same formula holds:
D(x+1)−D(x)=1+3u+(u mod2).
The lower full interval has length2b−1 and its pair sum falls one short of the pair-b weight 4^(b−1); the outer interaction calculation is the same after including the central singleton's contribution. For b=0, only the singleton switches. Then
```
D(x+1)−D(x)=u+(u mod2),
```
because each outer pair contributes 2w(a)=2^(a−1)+[a=1]. Thus there is precisely one zero gap, between the empty set and the singleton alone; all others are positive. The exact odd/even distinction is the hidden center direction, rather than any failure of mirror symmetry.

## Replay

```js
function D(x){if(!x)return 0;let u=Math.floor(x/2);return D(u)+(3*u*u-(u&1))/2+(x&1)*(1+3*u+(u&1))}
function direct(x,half){let A=[];for(let i=0;x>>i;i++)if(x>>i&1){if(!half&&i===0)A.push(0);else if(half)A.push(-i-1,i);else A.push(-i,i)}A.sort((a,b)=>a-b);let s=0;for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)s+=2**Math.max(0,A[j]-A[i]-2);return s}
for(let x=0;x<4096;x++){
 if(D(x)!==direct(x,true))throw Error("quadratic");
 for(let half of [true,false]){
  let b=0,y=x+1;while(!(y&1)){b++;y>>=1}let u=y>>1;
  let want=!half&&!b?u+(u&1):1+3*u+(u&1);
  if(direct(x+1,half)-direct(x,half)!==want)throw Error("gap");
 }
}
```

The square-root steering gives exact controlled-height representatives and exact gaps inside a large family, combining the earlier √2 splitting recursion, power-of-four mirror spacing, binary tournament tilings and Ferrers carry. It does not yet fill gaps between consecutive symmetric heights, so does not prove Chan–Pak.
