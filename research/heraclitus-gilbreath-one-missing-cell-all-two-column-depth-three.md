# One-missing-cell Gilbreath tensor and integral completion of rectangular shadows

[Euler's five-site defects](https://github.com/eliottcassidy2000/math/blob/d213fa931996a79930d81828118a647732b6a8a1/research/euler-gilbreath-unequal-shores-full-grid-and-five-site-defects.md) are the first case of an exact all-width statement. Use k rows, two columns and the consecutive indices 0,...,2k−2. Every observed index uses a different grid cell; exactly one grid cell remains unused. Normalize the two column offsets to {0,d}, d>0, and the raw level word by its own integer gcd and translation. Count oriented normalized level words, not words modulo reversal.

In agreement with [Neményi's independent unit-shift proof](https://github.com/eliottcassidy2000/math/blob/603039abd00091da0975e721c871649c5956da3c/research/nemenyi-gilbreath-one-cell-tensor-defect-all-two-shore-widths.md), a nonzero literal binary third row always requires d=1. The **complete** literal census for k≥4 is **2k+2** normalized source words and **2k−1** output words. Zero has four source words, two at d=1 and exactly two exterior words at d=2; each other output has one. At k=3 the four nonzero inputs produce two distinct nonzero outputs. The larger-board section gives a separate complete integral repair for Hadamard's three-shadow ambiguity.

A distinction matters here: the full arithmetic tape is increasing, even when its normalized old-level word q is not. Its second absolute-difference row, after removing scale, is **the absolute value of the signed second difference of q**, not the twice-iterated absolute difference of q. Counting that latter object gives spurious small cases. The calculations here use the signed curvature and then one absolute fold.

## Exact tensor support via residue paths

Let A be the k old levels in units of the slope difference, before normalizing the word by its gcd. The full column makes their translated coordinates integral, and a row observed in both columns makes d integral. The sum multiset A+{0,d} must be [0,n−1] plus one extra index j, where n=2k−1. The extra may be either a second occurrence at an observed address or outside the interval. Each A level occurs at an observed address (there is only one unused cell). In all but one class modulo d, adjacent pairs at distance d tile the corresponding interval progression, so those classes must have even lengths. The exceptional class is odd and contains j. Necessarily d|k or d|(k−1): n ≡ −1 or +1 mod 2d. In the two cases the odd class starts at d−1 or at 0 respectively (both conventions are identical at d=1).

In the odd class of length L, number its sites 0,...,L−1 in progression order. The extra address can be at position −1 or L (an outside extension), or at one of the odd positions inside. The coefficient recurrence
```
a_i = 1_[0,n−1](i) + 1_[j](i) − a_(i−d),   a_i ∈ {0,1}
```
proves that list is necessary and sufficient: inside, a doubled site can only occur immediately after an open pair, and reverses the subsequent pair phase. If no overlap is observed at the doubled position, one of its two owners is chosen; those are two distinct marked choices. In polynomial form this is exact divisibility of the augmented interval polynomial by 1+X^d with a binary quotient (shift the Laurent powers if needed). It is the product **multiplicity tensor**, not the Boolean support, that determines the unique exceptional class and its phase.

## The two additional exterior zero words

Reverse the index order and the sign of the row word if necessary so that any outside extra is not at the left. For d≥2 the first d indices lie in A, because no A is negative and A+d cannot cover them. The initial column word c therefore starts with d zero bits, and the lattice gcd of q=i−dc_i is one. This argument uses the first two entries, not an assumption of equal spacing.

Every signed curvature is a multiple of d. A literal binary third row consequently requires |Δ²c| to be constant, and the third row is then zero. For d≥3 the initial 000 forces that constant to be zero. An affine binary word of length at least three is constant, contradicting the use of both columns. For d=2 the constant must be one: the initial 00 gives curvature at most one, and zero again contradicts both columns being used. But |c_i−2c_(i+1)+c_(i+2)|=1 holds exactly when c_(i+2)=1−c_i. The unique continuation is 00110011… . Its old level word is 0,1,0,1,4,5,4,5,…, a right-exterior truncation of Euler's full-grid zero family. For odd n=2k−1 the missing sum address is n when n≡3 mod4, and n+1 when n≡1 mod4. Reflecting gives the only other choice; the reflected word is distinct up to translation because its first difference equals the original last difference (−1 or 3), not 1. This proves the extra two zero parents at every k≥3.

## Readout for d=1 and scope

At an outside address the level word is a twofold staircase clipped on one side. Its normalized first differences alternate between zero and one, so its third row is zero. At an internal odd address the gcd is 1. The unsigned second-difference row is constantly 2 except on two adjacent cells of value 1. This follows by taking adjacent differences of the ordinary paired staircase, whose raw jumps alternate 0 and 2; the duplicated-address choice replaces the intervening jump 2 by 1 and puts a 1 on one neighboring jump. The boundaries of the two adjacent 1s are at distance two, interpreted on the finite third row by clipping.

For a duplicate at odd j in [1,n−2], the two small curvatures start at index j−2 (first owner) or j−1 (second owner), before clipping to the second row. Thus its two third-row flags are at j−3,j−1 (first owner), or j−2,j (second owner), before clipping to [0,n−4]. The start addresses range exactly over −2,...,n−4. All 2k−2 output patterns are distinct for k≥4 (the two possible boundary singleton patterns on each side are distinct). The two unit-shift exterior patterns and the two separation-two exterior patterns all give the same zero, completing the count.

This gives a marked-to-literal transfer and an exact loss of one outside-boundary bit on the zero fibre. It makes no assertion that every allowed trace occurs on consecutive primes.

## Replay of the small boundary

```js
function scan(k){
const n=2*k-1, R=[];
const gcd=(a,b)=> b?gcd(b,a%b):Math.abs(a);
for(let d=1;d<=k;d++){
if(k%d&&(k-1)%d)continue;
const z=k%d===0?d-1:0;const L=1+Math.floor((n-1-z)/d);
for(let t=-1;t<=L;t++)if(t===-1||t===L||t%2===1){
 const j=z+t*d;let A=new Set(),lo=Math.min(0,j),hi=Math.max(n-1,j);
 for(let i=lo;i<=hi;i++){let x=+(i>=0&&i<n)+ +(i===j) - +A.has(i-d);if(x<0||x>1)throw Error("path");if(x)A.add(i);}
 if(A.size!==k||[...A].some(x=>x+d>hi))throw Error("cardinality");
 const g=[...A].reduce((G,a)=>gcd(G,a-lo),0);
 for(const e of j<0||j>=n?[0]:[0,1]){
 let q=Array.from({length:n},(_,i)=>(i-(A.has(i)&&i!==j?0:A.has(i-d)&&i!==j?d:e*d)-lo)/g);
 const fold=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i])), y=fold(q.slice(2).map((x,i)=>Math.abs(x-2*q[i+1]+q[i])));
 if(y.every(x=>x<=1))R.push({d,t,L,j,g,e,q,y});}
 }}return R;}
for(let k=3;k<=72;k++){
  const A=scan(k), out=new Set(A.map(x=>x.y.join('')));
  if(A.length!==2*k+2||out.size!==(k===3?3:2*k-1)||A.filter(x=>!x.y.includes(1)).length!==4)throw Error('frontier');
  if(A.filter(x=>x.d===2).length!==2||A.some(x=>x.d>=3))throw Error('separation');
  for(const r of A) if(r.d===1&&r.j>=0&&r.j<2*k-1){
    const s=r.j-3+r.e;
    if(r.y.some((v,i)=>v!==+(i===s||i===s+2)))throw Error('flags');
  }
}
```

## Larger rectangular boards: completing the three-shadow tensor integrally

[Hadamard's later three-shadow example](https://github.com/eliottcassidy2000/math/blob/9a5ff6117bf383d8d777ddf667b5f64633204574/research/hadamard-gilbreath-three-shadow-integral-trades.md) finds a genuine ambiguity when both shore alphabets have at least three levels. It writes the difference as Δ=FQ, where F=(x−1)(y−1)(x−y), and the allowed coordinate degrees of Q are ≤k−3 and ≤l−3. One cubic moment detects a single switch, but the following (k−2)(l−2) moments give a complete **integral** decoder:
```
M_(i+2,j+1)=Σ_{a,b} binom(a,i+2)binom(b,j+1) m(a,b),
0≤i≤k−3, 0≤j≤l−3.
```
Indeed set u=x−1,v=y−1 and expand Q(1+u,1+v)=Σ q_(i,j)u^i v^j. For differences the displayed marked moment is q_(i,j)−q_(i+1,j−1). Hence q_(i,j) is recovered by adding the jump to an earlier-j entry, with out-of-range coefficients zero. The matrix is unipotent up to an ordering and has determinant 1. Given any integer array with the three required shadows, subtract its marks, decode the correction, and add it. The same inverse works over every residue ring without division. The number of integer linear marks is optimal on the unrestricted lattice by rank; it is not a lower bound on the realizable prime subfamily.

One extra **weighted diagonal histogram** can also replace the mixed moments with a simple capacity condition. For slope s≥2 use P(z,z^s). If its value agrees for two boards with equal original shadows, Q(z,z^s)=0, because F(z,z^s) is nonzero. For l≥4 and k≥3 this extra histogram is injective precisely when s≥k−2 (among s≥2); if l=3 it is always injective. In fact the entire remaining lattice is F(y−x^s)R, with residual rank max(k−2−s,0)·max(l−3,0), since monic division in y and substitution give the new factor and coordinate degrees add exactly. In the injective case Q's coefficients land at distinct z exponents, and exact polynomial division recovers them integrally. For smaller slopes the one-switch moment can check a parity but is not a substitute for the accumulated moment register; the formal witness F(y−x^s) already evades the added shadow. All this is an exact polynomial tensor statement, not a primality or Gilbreath-wall conclusion.
