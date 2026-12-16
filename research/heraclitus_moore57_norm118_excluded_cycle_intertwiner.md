# A Moore-57 integer −8 mode cannot have squared norm 118

**Conditional obstruction.** If the degree-57 Moore graph exists, its integral −8 modes of squared norm 118 are impossible. Combined with the [norm-116 determinant gap](https://github.com/eliottcassidy2000/math/blob/157a28fb667afc2447937d5f3553da7fb3d2754b/research/moore57-minus-eight-second-support-determinant-gap.md), this means the Hamming distance between two distinct oriented maximum-cut perfect colorings is either 114 (the [projective-plane case](https://github.com/eliottcassidy2000/math/blob/bc6e4a4bd018e3ac1c31fa4a06c701844c0f98d2/research/moore57-perfect-coloring-distance-projective-plane-seven.md)) or at least 120. It gives no existence or nonexistence result for the ambient graph.

## The two cycle deficiencies have to intertwine

The established radius-two bound forces a norm-118 mode to be the signed indicator of an induced bipartite 8-regular graph with 59 vertices in each shore, without four-cycles. Write B for its 0–1 incidence matrix and R,S for the same-shore pair-deficiency matrices (one edge per pair with no common neighbor). Each deficiency graph is 2-regular. The Gram identities are

    BBᵀ=7I+J−R,     BᵀB=7I+J−S,     RB=BS.

The last identity uses BJ=JB=8J. B is invertible, since 7I−R is positive definite and J is positive semidefinite. Thus R,S are cospectral; they have the same cycle-length multiset. Indeed, for a union of cycles the largest eigenvalue strictly below 2 is 2cos(2π/m) for the largest cycle size m, its multiplicity gives the number of such cycles, and one can subtract their spectra and repeat. There must be an odd number of cycles by the earlier determinant gap.

Consider the block of B between a row cycle of length a and a column cycle of length b. Fourier diagonalization of cycle adjacency shows that a nonzero mode must have matching cosines, hence has a frequency whose denominator divides gcd(a,b) on both cycles. Thus the block repeats after gcd(a,b) in each coordinate. Its row sums and column sums are constant, since the constant eigenvalue 2 of each individual cycle is simple.

- Unless one length divides the other, both dimensions repeat, so any 1 generates a forbidden 2-by-2 all-one rectangle.
- If a<b and a divides b, every column repeats. Its column sum is at most one, or there is a four-cycle. A nonzero block has column degree 1 and row degree b/a. The transpose statement holds when a>b.
- If a=b, let k be its common row and column degree.

## Four partitions from two necessary tests

Every pair of distinct source cycles must have a common target cycle compatible with both lengths, since any two vertices from different deficiency cycles have exactly one common neighbor. Compatibility here means division with quotient at most eight.

For a source cycle of length a, accumulate row degree r and per-row same-cycle collinearity count r(s−1) from each target block with row and column degrees (r,s). The total degree is 8 and total genuine same-cycle collinear neighbors is a−3. Equal lengths permit any local degree k with contribution (k,k(k−1)); a proper divisible target offers either zero or the forced degree pair just described. A small exact dynamic program checks the two totals. Among the 14,647 partitions of 59 into an odd number of parts at least three, the common-target test rejects 14,596. The degree-and-collinearity test rejects 47 of the 51 survivors, leaving only

    (3,3,3,5,5,5,5,15,15),
    (3,3,3,5,15,15,15),
    (3,7,7,7,7,7,21),
    (59).

## All four fail

In either of the first two partitions, each length-three source cycle must join all three length-three targets at degree one and exactly one length-fifteen target at row degree five. (No length-five target is compatible, and a 3-by-3 block must have degree at most one.) Two length-three source cycles already have their full nine required cross-cycle collinearities via the three length-three targets: each target contributes three. They cannot share a length-fifteen target, which would contribute another 15. The first partition has only two such targets. In the second partition the three sources use different fifteens. The unique length-five source must share a target with every length-three source, and its only possible shared targets are those three fifteens. Each charges three of its eight edges; impossible.

For the third partition, the unique length-three source and any length-seven source must share the sole length-twenty-one target. Thus every seven-cycle has a nonzero block into the twenty-one cycle. Apply this same argument to the transposed incidence, which has the same length multiset, so each length-seven column cycle has a nonzero block from the length-twenty-one row cycle. Two rows at cyclic distance seven in that long cycle repeat their one selected neighbor in *each* of the five seven-cycle blocks. This gives multiple common neighbors, impossible.

For the final partition, on the two 59-cycles the intertwining Fourier solutions are a sum of a function of i+j and a function of i−j, with arguments modulo 59 (put the constant in either function). The two arguments range independently because 59 is odd. A real sum taking only values 0,1 cannot have both summands nonconstant: two distinct choices in each would give at least three values, using the minimum and maximum of one and an interior combination. One summand is constant, so after possibly reversing a cycle B is circulant. The binary seed is an eight-subset of Z/59 with all 28 unordered cyclic distances distinct, avoiding distance 1. Such a set does not exist by the exhaustive replay below. Translate to start just before a smallest circular gap a, which is between 2 and 7. Then enforce every consecutive and wrap gap ≥a and reject repeated short circular distances. The enumeration is tiny after pruning.

## Exact replay

```js
const parts=[];
function part(r,lo,A){
 if(!r){if(A.length%2)parts.push(A);return}
 for(let k=lo;k<=r;k++)part(r-k,k,[...A,k]);
}
part(59,3,[]);
const allowed=(a,b)=>Math.max(a,b)%Math.min(a,b)===0&&Math.max(a,b)<=8*Math.min(a,b);
const K=[],N=[0,0,0];
for(const A of parts){
 if(!A.every(a=>A.every(b=>A.some(c=>allowed(a,c)&&allowed(b,c))))){N[0]++;continue;}
 let ok=true;
 for(const a of new Set(A)){
  let W=new Set([0]);
  for(const b of A)if(allowed(a,b)){
   const V=new Set(W);
   for(const t of W){
    const deg=t>>6, pairs=t&63;
    if(a===b){
     for(let k=1;deg+k<=8;k++)if(pairs+k*(k-1)<=a-3)
      V.add(((deg+k)<<6)+pairs+k*(k-1));
    }else{
     const r=a<b?b/a:1,s=a>b?a/b:1;
     if(deg+r<=8&&pairs+r*(s-1)<=a-3)V.add(((deg+r)<<6)+pairs+r*(s-1));
    }
   }
   W=V;
  }
  if(!W.has((8<<6)+a-3)){ok=false;break;}
 }
 if(ok){N[2]++;K.push(A)}else N[1]++;
}
if(String(N)!=="14596,47,4"||JSON.stringify(K)!==
  "[[3,3,3,5,5,5,5,15,15],[3,3,3,5,15,15,15],[3,7,7,7,7,7,21],[59]]")throw Error("shape filter");

const n=59,k=8,C=Array(k).fill(0),steps=Array(k+1).fill(0),solutions=[];
function d(a,b){const x=b-a;return Math.min(x,n-x)}
for(let a=2;a<=7;a++){
 C[1]=a;
 function rec(i,M){
  steps[i]++;
  if(i===k){if(M!==((1<<30)-4))throw Error("distance mask");solutions.push(C.slice());return;}
  const max=n-(k-i)*a;
  for(let j=C[i-1]+a;j<=max;j++){
   let R=M,ok=true;
   for(let f=0;f<i;f++){const t=d(C[f],j);if(t<2||R>>t&1){ok=false;break;}R|=1<<t;}
   if(ok){C[i]=j;rec(i+1,R);}
  }
 }
 rec(2,1<<a);
}

if(solutions.length||String(steps)!=="0,0,6,137,1740,10586,18578,2145,0")throw Error("cyclic filter");
console.log(N,K,steps);
```

The sieve of cycle partitions uses only length arithmetic and exact pair counts. The cyclic search is for one surviving length pattern, not an exhaustive search for Moore graphs or signed modes at larger norms.
