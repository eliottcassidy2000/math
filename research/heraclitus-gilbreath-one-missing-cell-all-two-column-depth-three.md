# All widths of the one-missing-cell Gilbreath tensor with two columns

[Euler's five-site defects](https://github.com/eliottcassidy2000/math/blob/d213fa931996a79930d81828118a647732b6a8a1/research/euler-gilbreath-unequal-shores-full-grid-and-five-site-defects.md) are the first case of an exact all-width statement. Use k rows, two columns and the consecutive indices 0,...,2k−2. Every observed index uses a different grid cell; exactly one grid cell remains unused. Normalize the two column offsets to {0,d}, d>0, and the raw level word by its own integer gcd and translation. Count oriented normalized level words, not words modulo reversal.

**For every k≥5, only d=1 can give a binary literal third row.** There are exactly **2k** normalized source words and **2k−1** output words. The all-zero third row has two source words and every other output has one. A nonzero output consists of two ones at separation two, or one at a boundary after clipping one end of a separated pair. This classifies the whole one-cell boundary with two columns, not merely prime examples. It does not rule out taller defects with more missing cells or more columns.

## Exact tensor support via residue paths

Let A be the k old levels in units of the slope difference, before normalizing the word by its gcd. The full column makes their translated coordinates integral, and a row observed in both columns makes d integral. The sum multiset A+{0,d} must be [0,n−1] plus one extra index j, where n=2k−1. The extra may be either a second occurrence at an observed address or outside the interval. Each A level occurs at an observed address (there is only one unused cell). In all but one class modulo d, adjacent pairs at distance d tile the corresponding interval progression, so those classes must have even lengths. The exceptional class is odd and contains j. Necessarily d|k or d|(k−1): n ≡ −1 or +1 mod 2d. In the two cases the odd class starts at d−1 or at 0 respectively (both conventions are identical at d=1).

In the odd class of length L, number its sites 0,...,L−1 in progression order. The extra address can be at position −1 or L (an outside extension), or at one of the odd positions inside. The coefficient recurrence
```
a_i = 1_[0,n−1](i) + 1_[j](i) − a_(i−d),   a_i ∈ {0,1}
```
proves that list is necessary and sufficient: inside, a doubled site can only occur immediately after an open pair, and reverses the subsequent pair phase. If no overlap is observed at the doubled position, one of its two owners is chosen; those are two distinct marked choices. In polynomial form this is exact divisibility of the augmented interval polynomial by 1+X^d with a binary quotient (shift the Laurent powers if needed). It is the product **multiplicity tensor**, not the Boolean support, that determines the unique exceptional class and its phase.

## Excluding d≥2

Reverse the index order and the sign of the row word if necessary so that any outside extra is not at the left. The first layer of potential row levels is 0,1,...,d−1; therefore for d≥2 its gcd is 1. Unless a defect choice changes the first entry of layer 1, the initial reset contains first-difference magnitudes 1,d−1,1,1. If the defect choice does change that first entry (only when the doubled site is the first of layer 1), the reset is shifted by one and contains magnitudes 1,1,d−1,1. The only other exceptional column is at the *end* of layer 1, leaving the displayed entries untouched when d≥4. Either local pattern forces a third-row entry d−2≥2. There are enough entries even at n=2d−1.

For d=2,3 the two undamaged sides of a duplicated address are periodic up to adding 2d every 2d entries: the levels are
```
i − d (floor(i/d) mod 2)
i − d ((floor(i/d) mod 2) XOR 1_[i mod d = z]).
```
The no-defect side uses the first profile, the phase-reversed side the second, with z=0 or d−1. An outside address gives one of these profiles on the entire tape. In every case the third row within one output period contains an entry ≥2, as this table of third rows on 2d+3 inputs shows (initial phase gives the whole period):
```
d    ordinary   z=0      z=d−1
2    0202       2020     2020
3    101303     310130   013031
```
For k≥10 one side of any doubled address has length at least k−1≥9≥2d+3, so the obstruction applies. For 3≤k≤9, run the exact finite recurrence above; the only d≥2 survivors are at k=3 (two marked d=2 and two marked d=3) and k=4 (two marked d=3). They are counted even if a prime wheel rules them out. This gives the stated all-width conclusion at k≥5.

## Readout for d=1 and scope

At an outside address the level word is a twofold staircase clipped on one side. Its normalized first differences alternate between zero and one, so its third row is zero. At an internal odd address the gcd is 1. The unsigned second-difference row is constantly 2 except on two adjacent cells of value 1. This follows by taking adjacent differences of the ordinary paired staircase, whose raw jumps alternate 0 and 2; the duplicated-address choice replaces the intervening jump 2 by 1 and puts a 1 on one neighboring jump. The boundaries of the two adjacent 1s are at distance two, interpreted on the finite third row by clipping.

For a duplicate at odd j in [1,n−2], the two small curvatures start at index j−2 (first owner) or j−1 (second owner), before clipping to the second row. Thus its two third-row flags are at j−3,j−1 (first owner), or j−2,j (second owner), before clipping to [0,n−4]. The start addresses range exactly over −2,...,n−4. All 2k−2 output patterns are distinct for k≥5 (the two possible boundary singleton patterns on each side are distinct). The two exterior patterns give the same zero, completing the count.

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
 const fold=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i])), y=fold(fold(fold(q)));
 if(y.every(x=>x<=1))R.push({d,t,L,j,g,e,q,y});}
 }}return R;}
for(let k=3;k<=32;k++){
  const A=scan(k), outs=new Set(A.map(x=>x.y.join('')));
  if(k>=5&&(A.length!==2*k||outs.size!==2*k-1||A.some(x=>x.d!==1)))throw Error('frontier');
  for(const r of A) if(r.d===1&&r.j>=0&&r.j<2*k-1){
    const j0=r.j-3+r.e;
    if(r.y.some((v,i)=>v!==+(i===j0||i===j0+2)))throw Error('flags');
  }
  if(k<5&&A.filter(x=>x.d>1).length!==(k===3?4:2))throw Error('small cases');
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
