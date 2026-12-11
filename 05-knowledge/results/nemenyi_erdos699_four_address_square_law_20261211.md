# The four-address law just beyond the critical rational-strip scale

**Proved (address geometry, not prime witnesses).** For the reduced addresses of [Hardy's rational strips](https://github.com/eliottcassidy2000/math/commit/dd5c6c5cf28317ae573398ccee701f224add145a), use per-row budget λ√n. In the next band **2 ≤ λ < √6**, each sufficiently large column has one to four addresses. Four addresses occur exactly when there is a pair of absolute determinant two, and that pair is unique. Columns with at least five addresses occur with positive limiting lower proportion for every λ>√6. This continues [Shannon's law below 2](https://github.com/eliottcassidy2000/math/commit/59aff357cce12bc01b641a7e769994a69fc49278).

Put S=λ²/4, Z=ζ(2), and denote by p_r the limiting column proportion with r addresses, over X≤n<2X and 1≤j≤n/2. Write

    J_k(S) = integral_(k−S)^S log(S/|z|) log(S/|k−z|) dz,
             interpreted as zero when k ≥ 2S.
    M = 2S/Z,     F = J_2(S)/(2Z),     B = J_1(S)/Z+F.

Then in this band the probabilities are

    p_0=0,    p_1=3−2M+B−F,    p_2=3M−3−2B+3F,
    p_3=B−M+1−3F,    p_4=F.

At λ=2.4 this predicts about 48.82%, 29.69%, 19.09%, and 2.41%. Four-address columns turn on cubically: as λ↓2 from above, p_4 is asymptotic to `2(λ−2)^3/(3ζ(2))`.

## Four directions forced by two

As in Shannon's note, the lattice `(q,nh−qj)/√n`, after the determinant-one transform `(v,w) → (v+w/2,−v+w/2)`, puts the reduced fractions in one-to-one correspondence with primitive directions in the square `[-s,s]^2`, `s=λ/2`, modulo sign. The constraints on h/q and the exclusion of q=0 follow for all sufficiently large n as in that note. Distinct directions have determinant magnitude in {1,2}, since the square gives the upper bound 2s²<3. At least one direction exists by Minkowski since s≥1, including equality by discreteness and slightly enlarged squares.

If a pair v,w has determinant two in magnitude, its columns are congruent modulo 2 in any integral lattice basis: they are both nonzero modulo 2 by primitivity, and they are dependent there. Thus a=(v+w)/2 and b=(v−w)/2 are lattice vectors in the square, and they form a basis by their determinant. The four primitive directions a,b,a+b,a−b are all in the square. Any other z=ma+nb would have `|m+n|≤2` and `|m−n|≤2`, by comparing with a−b and a+b. Equivalently `|m|+|n|≤2`. The primitive possibilities are just the four directions already listed. Among their six pairs only (a+b,a−b) has determinant two. If no pair has determinant two, any two directions form a basis and every further direction must be v+w or v−w up to sign. They cannot both occur.

The upper endpoint is sharp. At `s_0=√(3/2)` the basis `(s_0,s_0),(0,2s_0/3)` has determinant one. There is one vertical primitive direction and four more represented by `(s_0, y)` for `y = −s_0, −s_0/3, s_0/3, s_0`. All are strictly inside once s>s_0; the open set of lattices with this property has positive Haar measure. This proves the sharpness assertion in the address census by equidistribution (using “at least five” there). Likewise the square lattice gives a nonempty open set with a determinant-two pair for any s>1.

## The pair integral for every determinant

For any fixed cutoff and integer k≥1, the Haar expected number of unordered direction pairs with determinant magnitude k is

    E pairs_k = φ(k) J_k(S)/(k ζ(2)),

with φ(1)=1. To see the orbit multiplicity, send the first primitive vector to e_1 and write the second as (a,k); the stabilizer of e_1 changes a by multiples of k. Its primitivity is precisely gcd(a,k)=1. This gives φ(k) orbits of positively oriented ordered pairs, each with trivial common stabilizer. Unfold each orbit using the determinant-one column measure `δ(det−1) dv dw/Z` (normalization as in Shannon's note). Sending the columns (v,w) to (v,a v+k w) has Lebesgue Jacobian k² and scales the determinant by k. Hence the unfolded measure becomes `δ(det−k) dv dw/(k Z)` in the actual pair coordinates. Every unordered unoriented pair has four realizations of positive determinant. Over the square, the signed product of two scalar coordinates under Lebesgue measure has density `2 log(S/|z|)` for `|z|<S`; the determinant is the difference of two independent such products in these coordinates. The factor four in their convolution cancels the four realizations. The stated integral follows. In particular for every fixed λ, summing this formula over k gives the second factorial moment even outside the four-address regime.

By the primitive Siegel formula, E N=M. In the four-address band, E binom(N,2)=B, and p_4 is exactly E pairs_2=F. Solving these and the total-mass identity gives the claimed probabilities. For S=1+ε, substitute z=1+εu in J_2. The product of the logs is uniformly ε²(1−u²)+O(ε³) for −1≤u≤1, so J_2=(4/3)ε³+O(ε⁴). Since ε∼λ−2, this gives the cubic onset.

For transfer to columns use [Jana's primitive horocycle equidistribution](https://arxiv.org/abs/2104.07640), as in Shannon's census: fix gcd(n,j)=g and apply the corresponding fixed determinant-one diagonal change of scale, then let the bound on g grow. The fraction skipped at g>G is O(1/G) by summing over common divisors. Reflection folds the full row in half up to the boundary columns. A primitive vector on a square side has Haar probability zero by the primitive Siegel formula. Moreover for each fixed square, the number of primitive directions is uniformly bounded: if two independent vectors occur there, each other vector is determined by its two integer determinants against them, bounded by 2S; if not, there is at most one. Thus both the indicator laws and fixed-cutoff factorial moments transfer, without an unbounded-test issue.

## Replay

Enumerate 3,800,550 exact columns at three cutoffs with 1300≤n<2600; verify the determinant-two uniqueness in every four-address column. At λ=2.4 the exact observed four-address proportion is 0.02398469 against 0.02408567 from the integral. This sharpens geometric address multiplicity only; the presence of a suitable prime remains a separate requirement.

```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
function J(S,k){
 if(2*S<=k)return 0;
 const B=[k-S,...[0,k].filter(x=>k-S<x&&x<S),S];let I=0;
 for(let j=1;j<B.length;j++){
  const delta=(B[j]-B[j-1])/50000;
  for(let i=0;i<50000;i++){
   const z=B[j-1]+(i+.5)*delta;
   I+=Math.log(S/Math.abs(z))*Math.log(S/Math.abs(k-z))*delta;
  }
 }
 return I;
}
function predict(l){
 const S=l*l/4,Z=Math.PI**2/6,M=2*S/Z,F=J(S,2)/(2*Z),T=J(S,1)/Z+F;
 return [0,3-2*M+T-F,3*M-3-2*T+3*F,T-M+1-3*F,F];
}
function census(X,l){
 const counts=Array(5).fill(0);let total=0;
 for(let n=X;n<2*X;n++){
  const Y=Math.floor(l*Math.sqrt(n)),A=Array.from({length:(n>>1)+1},()=>[]);
  for(let q=1;2*q<=Y;q++)for(let h=0;2*h<=q;h++)if(gcd(h,q)===1){
   const R=Y-2*q,L=Math.max(1,Math.ceil((h*n-R)/q)),U=Math.min(n>>1,Math.floor((h*n+R)/q));
   for(let j=L;j<=U;j++)A[j].push([q,h]);
  }
  for(let j=1;j<A.length;j++){
   const B=A[j];let k2=0;
   for(let i=0;i<B.length;i++)for(let k=i+1;k<B.length;k++){
    const d=Math.abs(B[i][0]*B[k][1]-B[i][1]*B[k][0]);
    if(d<1||d>2)throw Error("pair determinant");
    if(d===2)k2++;
   }
   if(B.length<1||B.length>4||k2!==+(B.length===4))throw Error([l,n,j,B.length,k2]);
   counts[B.length]++;total++;
  }
 }
 return {l,total,counts,observed:counts.map(c=>c/total),predicted:predict(l)};
}
console.log([2.05,2.22,2.4].map(l=>census(1300,l)));
```
