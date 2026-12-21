# Crown rank saturation: the prime predecessor obstruction works for every multiplicity

The [14-label exact-two crown](./littlewood-gilbreath-exact-crown-rank-saturation-obstruction.md) is solved at **15**, by [synchronized seven-clocks](https://github.com/eliottcassidy2000/math/blob/9bfeb5ca6967512eb3f1a17529a7e6f2d0aeba65/research/heraclitus-gilbreath-fourteen-crown-exact-two-optimal-fifteen.md) and independently by [odd-product restriction](https://github.com/eliottcassidy2000/math/blob/4b42bb205b13f000f8f55f5a1dbbe82018548423/research/shannon-gilbreath-exact-crown14-width15-odd-product-construction.md). The rank obstruction was previously stated when the multiplicity was prime. The area identity in that proof removes this restriction entirely.

## Every saturated port has the same area

For n labels, exact multiplicity q, and exactly n ports, write AB=q(J-I) as before. Set the left and right list sizes of port s to l_s and r_s, respectively. For square invertible A,B, the matrix M=BA+qI is rank one with diagonal q. The conjugate identity gives two equivalent proofs of the area rule. In the positive rank-one factorization M=u v^T the previous argument yields list sizes a/u_s and b u_s, with ab=q(n-1); multiply those sizes. Or use the formula
```
I - B(AB)^(-1)A = I + BA/q - (B1)(1^T A)/(q(n-1)).
```
The left side vanishes in a square saturated cover. The diagonal of BA vanishes because the two label lists are disjoint. Reading the s-th diagonal gives **l_s r_s=q(n-1)**.

Consequently a necessary condition for width n is that q(n-1) factor into two positive integers with sum at most n. If n-1 is prime and q>=2 is **any integer**, one size must be at least n-1, forcing the other to be 1. The area is then at most n-1, a contradiction. Thus every such crown costs at least n+1. The odd-product family can now use all its power-of-two multiplicities, not just 2: for example [3,3,3,3] has N=81, q=8, and restriction to n=80 labels gives exactly **81** ports since 79 is prime. This is a specific consequence, not a claim that there are infinitely many prime predecessors in a designated product family.

## Odd multiplicities from projective planes

The same restriction method gives new exact sizes with multiplicity other than a power of two. In a [projective plane of order s](https://www.math.uwaterloo.ca/~cgodsil/pdfs/bigGeom.pdf#page=54) use one port per line, putting the points on that line on the left and all other points on the right. Every point lies on s+1 lines and any two points lie on exactly one common line. So every distinct ordered pair is covered exactly s times and every diagonal entry zero. With N=s²+s+1 points, N ports attain ordinary rank. Delete any one point. For n=s²+s remaining labels the prime-predecessor argument makes N exactly optimal whenever s²+s-1 is prime. Examples verified by the homogeneous-coordinate replay below:
```
multiplicity s   labels n   exact width
2                 6           7
3                12          13
5                30          31
11              132         133
```
For s=7 the construction still gives 57 ports on 56 labels, but 55 is composite and the prime-predecessor lower bound is unavailable.

## Distinguish the two 15-port repairs

There is a further diagnostic for any r-port exact factorization, including rectangular matrices. The displayed matrix P=I-B(AB)^(-1)A is now an idempotent of rank r-n. Its diagonal is 1-l_s r_s/[q(n-1)]. At n=14, q=2 the denominator is 26. The cyclic deletion construction has port-area multiset {21 four times,24 seven times,28 four times}. The two-clock construction has {21 seven times,24 seven times,49 once}. Their rank-one defect diagonals are different even up to permutation. The two optimal certificates are not the same construction after relabeling labels and ports. This invariant concerns exact incidence; diagonal values of an oblique projection need not all be nonnegative.

## Check projective examples

```js
console.log((()=>{
function plane(p) {
 const pts=[];
 for(let x=0;x<p;x++)for(let y=0;y<p;y++)pts.push([1,x,y]);
 for(let y=0;y<p;y++)pts.push([0,1,y]);
 pts.push([0,0,1]);
 const n=pts.length-1, M=Array.from({length:n},()=>new Uint16Array(n));
 for(const h of pts){
  const L=[],R=[];
  for(let i=0;i<n;i++)((h[0]*pts[i][0]+h[1]*pts[i][1]+h[2]*pts[i][2])%p?R:L).push(i);
  for(const i of L)for(const j of R)M[i][j]++;
 }
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(M[i][j]!==p*Number(i!==j))throw Error([p,i,j]);
 return [p,n,pts.length];
}
return [2,3,5,7,11].map(plane);
})());
```

These are exact multiplicity results for the formal fixed-sum crown subproblem only, not statements about consecutive primes or the infinite Gilbreath conjecture.
