# Degree-57 Moore rounding with 112 exceptional rows

This extends the five-row rounding certificate posted in the math seminar. Let A be a symmetric fractional board of order 3250 with zero diagonal, entries in [0,1], and both nominal Moore projectors positive semidefinite. Write p_i=Σ_j A_ij(1−A_ij). If **every p_i<1/2 and at most 112 rows have p_i≥1/4**, nearest-bit rounding produces a degree-57 Moore graph. This is a certification theorem, not a claim that the frozen fixture has an iterate within these tolerances.

## 1. Localize the ternary defect

Let B be the rounded matrix. The sum of the two nominal projectors is I−J/3250, so they kill the constant vector and A has row sum 57. Their product is the positive semidefinite matrix (J−A²−A+56I)/225. Its diagonal is p_i/225. Therefore the absolute fractional off-diagonal defect is at most √(p_i p_j).

Write e_i=Σ_j|B_ij−A_ij|≤2p_i<1. Rounded row sums are integral, so B is also 57-regular. Positive and negative rounding errors in a row total δ_i=e_i/2 each. Then p_i≥e_i(1−e_i/2), since every individual error is at most e_i/2. Thus δ_i≤(1−√(1−2p_i))/2. To bound the change in (A²+A)_ij, use ΔB+AΔ+Δ, with Δ=B−A. The two products omit the ij error from the respective row budgets since A_ii and B_jj are zero. If that error is positive, each positive sum is bounded above by its row budget less the omitted error. Add the error back once. The negative bound follows by reversing signs. Consequently the change is at most δ_i+δ_j.

Put R=J−B²−B+56I. It is integral, and the bound √(p_i p_j)+δ_i+δ_j is strictly below 3/2, and strictly below 1 if either row has p<1/4. Thus R is hollow, has zero row sums, takes values in {−1,0,1}, and is supported on S×S, where S is the set of its nonzero rows. In particular |S|≤112. Every triangle or square of B lies entirely in S: an outside endpoint would produce a collided pair with nonzero R entry in its row. Also on any two distinct sites the total of the direct contact and the two-step contacts is at most two.

## 2. The same defect constrains both the inside and the outside

Let C=B[outside,S]. Since R commutes with B (regularity makes B commute with J), block multiplication gives CR[S,S]=0. An outside vertex cannot have just one neighbor in S, as its row of this product would be a nonzero row of R. Moreover, two sites of S sharing an outside neighbor cannot be adjacent or share any other neighbor, since that would produce a triangle or square touching the outside. In particular such a pair has defect zero.

Choose a column of R with nonzero entries. Write P and N for its positive and negative sites, each of size k since the column sums to zero. Let Z=S\(P∪N) and s=|S|, z=s−2k. Its own diagonal site lies in Z, so z≥1. At any outside neighbor of a positive site i, the equation CR=0 supplies a negative site also adjacent to that outside neighbor. Different outside neighbors require different negative sites, by the no-exterior-square rule, and none of those negative sites is adjacent to i. Thus
    57 ≤ k + degree of i into P∪Z.
The symmetric statement holds for each negative site. In particular each of the 2k signed sites has at least max(0,58−2k) neighbors in Z.

For k=1, the two signed sites have identical exterior neighbors, of common count t≤1. If ε is their direct adjacency bit, t+ε≤1. Each has 57−t−ε neighbors in the other s−2 internal sites, so their total direct and two-step count is at least 116−s−(t+ε)≥115−s. It cannot exceed two. Thus k=1 requires s≥113.

## 3. Charge pair contacts and eliminate every remaining radius

For n sites with total nonnegative integral occupancy a let F(a,n) be the least sum of w(w−1); convex balancing gives F(a,n)=nq(q−1)+2qr for a=nq+r. Use F(0,0)=0 and F(a,0)=∞ for a>0.

* Count ordered pairs of signed sites sharing a neighbor in Z. Each pair can appear at most twice. Hence **F(2k max(0,58−2k),z) ≤ 4k(2k−1)**.
* Count ordered pairs within P whose route is direct or has intermediate site in P∪Z. If x is the degree sum inside P, x is even and at most k(k−1). There are at least y=max(0,k(57−k)−x) contacts from P to Z. Thus **y≤kz and F(x,k)+x+F(y,z)≤2k(k−1)** for some such x.
* The two tests leave k≥46 for every nonzero column if s≤112, by the exact small-integer replay below. But an internal site i with column half-support k_i has exactly s−1−2k_i other sites with zero defect. Each of its outside neighbors needs at least one of these sites as another neighbor of that outside midpoint. Those partners are all distinct. Hence its internal degree is at least 57−s+1+2k_i≥38. For a graph on s internal sites, the sum of squared internal degrees counts all ordered direct and non-returning two-step contacts. Here it is at most 2s(s−1). But 38²>2(112−1), a contradiction.

Therefore R=0. Both the count argument and the proof of localization use the actual rounded adjacency, not only the sum of the SDP row impurities.

```js
const F=(a,n)=>{
  if(!n) return a ? Infinity : 0;
  const q=Math.floor(a/n); return n*q*(q-1)+2*q*(a-n*q);
};
let count=0,min=Infinity;
for(let s=2;s<=112;s++) for(let k=2;2*k<s;k++){
  const z=s-2*k;
  if(F(2*k*Math.max(0,58-2*k),z)>4*k*(2*k-1)) continue;
  for(let x=0;x<=k*(k-1);x+=2){
    const y=Math.max(0,k*(57-k)-x);
    if(y>k*z || F(x,k)+x+F(y,z)>2*k*(k-1)) continue;
    count++; min=Math.min(min,k); break;
  }
}
if(count!==93 || min!==46 || 38*38<=2*111) throw Error("integer bound");
console.log("93 relaxed profiles, every one with half-support at least 46");
```
