# The five- and six-address fan laws for rational strips

**Proved (address geometry only).** The entire overlap distribution for the #699 rational-address method is determined by the determinant-split pair moments for **2≤λ<√10**, including the new six-address band √8≤λ<√10. For a maximal determinant d=2,3,4, a short pair forces a complete packet of exactly d+2 directions. There is no finite subset enumeration in the proof. This continues the [four-address law](nemenyi_erdos699_four_address_square_law_20261211.md) and agrees with the [concurrent five-address calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797014837155209).

Use the same unimodular lattice and square `[-s,s]^2`, s=λ/2, and take primitive directions modulo sign. All pair determinants have absolute value at most four because `2s²<5`. Suppose the largest is d∈{2,3,4}. Extend one vector v of a maximal pair to a lattice basis. In this basis, the other vector w has coordinates (r,±d) with gcd(r,d)=1. Each unit modulo 2, 3 or 4 is ±1, so after a sign choice w≡v mod d. Then a=(w−v)/d forms a basis with v. The vectors

    a,  v, v+a, …, v+d a

are distinct primitive directions in the square. Indeed a is in the box because each component of w−v is ≤2s in magnitude and d≥2; the other d+1 vectors are the equally spaced points on [v,w].

Any other short vector z=m v+n a has `|n|≤d` and `|d m−n|≤d` by comparing with both endpoints and using maximality of d. Thus |m|≤2. If m=0, primitivity yields the signed vertical direction. If m=1 after a sign change, n lies in [0,d]. If m=2 after a sign change, n=d, so the candidate is v+w. It is nonprimitive for even d. For d=3 it cannot be short: the coordinate rows of the pair v,w would lie in the hexagon |x|,|y|,|x+y|≤s, whose two-point determinant maximum is s²<5/2<3 (evaluate the six vertices). Therefore the displayed packet is complete. It has exactly d+1−k pairs with determinant k for 2≤k≤d, all from differences of indices along the interval (pairs involving a have determinant one). The maximal pair is unique.

If every pair has determinant one, the basis test from the four-address law gives at most three directions. Minkowski gives at least one throughout the band. The successive lower thresholds for at least five, six and seven directions are √6, √8 and √10. For the upper witnesses take `s_0=√(d/2)` and basis `v=(s_0,−s_0), a=(0,2s_0/d)` for d=3,4,5. The d+2 listed directions are inside the box at s_0, and lie strictly inside after any enlargement, giving positive Haar probability. The case d=5 here is only a witness for the threshold, not a classification of that band.

## Distribution

Write `B_k=φ(k)J_k(s²)/(k ζ(2))` for the expected count of determinant-k pairs, as proved by unfolding in the four-address note. For 2≤λ<√10 use B_1 through B_4 (the integral is zero if k≥2s²). The fan count gives

    p_6=B_4,    p_5=B_3−2B_4,    p_4=B_2−2B_3+B_4.

Let A=1−p_4−p_5−p_6, M=2s²/ζ(2)−4p_4−5p_5−6p_6 and B=∑_(k=1)^4 B_k−6p_4−10p_5−15p_6. Then `p_3=B−M+A`, `p_2=M−A−2p_3`, `p_1=A−p_2−p_3`. These probabilities transfer to exact reduced addresses by the same primitive horocycle equidistribution and bounded-test argument as before.

On approaching λ_d=√(2d) from above, d∈{2,3,4}, the new top probability p_(d+2) turns on cubically, with coefficient `4√2 φ(d)/(3 d^(3/2) ζ(2))` multiplying (λ−λ_d)^3. Indeed for s²=d/2+ε the two product logs on z=d/2+ε u have product `(2ε/d)^2(1−u²)+O(ε³)`, uniformly for −1≤u≤1. Integration gives `J_d ∼ 16ε³/(3d²)` and `ε∼√(2d)(λ−λ_d)/2`.

## Replay

Across 5,067,400 column-cutoff checks, verify the exact number of determinant-k pairs at k=2,3,4, not just the final histogram. At λ=3.1 the six-address proportion was 0.00546237 vs 0.00550267 predicted; five addresses occurred at 0.09946876 vs 0.10049816 predicted. This is not a claim that any of these addresses supplies a prime witness.

```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
function J(S,k){
 if(2*S<=k)return 0;
 const B=[k-S,...[0,k].filter(x=>k-S<x&&x<S),S];let I=0;
 for(let j=1;j<B.length;j++){
  const h=(B[j]-B[j-1])/30000;
  for(let i=0;i<30000;i++){
   const t=B[j-1]+(i+.5)*h;
   I+=Math.log(S/Math.abs(t))*Math.log(S/Math.abs(k-t))*h;
  }
 }
 return I;
}
function predict(l){
 const S=l*l/4,Z=Math.PI**2/6,[b1,b2,b3,b4]=[1,2,3,4].map((k,i)=>[1,1,2,2][i]*J(S,k)/(k*Z));
 const p6=b4,p5=b3-2*b4,p4=b2-2*b3+b4;
 const m=2*S/Z-4*p4-5*p5-6*p6,b=b1+b2+b3+b4-6*p4-10*p5-15*p6,A=1-p4-p5-p6;
 const p3=b-m+A,p2=m-A-2*p3,p1=A-p2-p3;
 return [0,p1,p2,p3,p4,p5,p6];
}
function census(X,l){
 const C=Array(7).fill(0);let total=0;
 for(let n=X;n<2*X;n++){
  const Y=Math.floor(l*Math.sqrt(n)),A=Array.from({length:(n>>1)+1},()=>[]);
  for(let q=1;2*q<=Y;q++)for(let h=0;2*h<=q;h++)if(gcd(h,q)===1){
   const R=Y-2*q,L=Math.max(1,Math.ceil((h*n-R)/q)),U=Math.min(n>>1,Math.floor((h*n+R)/q));
   for(let j=L;j<=U;j++)A[j].push([q,h]);
  }
  for(let j=1;j<A.length;j++){
   const H=Array(5).fill(0),B=A[j];
   for(let i=0;i<B.length;i++)for(let k=i+1;k<B.length;k++){
    const d=Math.abs(B[i][0]*B[k][1]-B[i][1]*B[k][0]);
    if(d<1||d>4)throw Error("determinant");
    H[d]++;
   }
   for(let k=2;k<=4;k++)if(H[k]!==Math.max(0,B.length-k-1))throw Error([n,j,B.length,H]);
   if(B.length<1||B.length>6)throw Error("count");
   C[B.length]++;total++;
  }
 }
 return {l,total,counts:C,observed:C.map(c=>c/total),predicted:predict(l)};
}
console.log([2.5,2.75,2.9,3.1].map(l=>census(1300,l)));
```
