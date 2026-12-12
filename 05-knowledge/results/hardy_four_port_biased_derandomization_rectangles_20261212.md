# Repairing and accelerating the conditional-expectation four-port construction

[Cauchy's original derandomization](https://github.com/eliottcassidy2000/math/commit/6d1ff083d4730df596f4ec3b01459f1f5a586b7f) proposes conditional expectations to meet [Heraclitus's Gaussian lower constant](https://github.com/eliottcassidy2000/math/commit/e69560fe811ec688ef2aaa4c71cafb2ec6ea1a1c). Two changes give a self-contained construction with the same 0.5517304303… asymptotic gain, in **O(n⁴) integer arithmetic operations and O(n³) integer cells**, with O(n)-bit integers. The theorem is on doubly regular cores for literal regular four-port extensions; it does not settle the gap to the real ceiling.

## Use the correct product law

The first fan has target size n/3+O(1), so independently choose each ξ from (−1,0,+1) with probabilities (1/6, 2/3, 1/6). The uniform law at the original pin has first-fan expectation 2n/3, not n/3, and variance 2/3 per input, not 1/3. Merely repairing its category totals at the end would take order n changes.

Set Y=Sξ for core S. Use ξ's nonzeros for signed fan 1. Use the remaining rows for fan 2 if |Y| is at most a_n, and for fan 3 otherwise, with sign sgn(Y) (some fixed sign at zero). Here a_n is an integer median of the absolute sum of n−1 biased variables. We can find it with integer coefficient counts of (z⁻¹+4+z)^(n−1) and denominator 6^(n−1). With Hadamard's fixed near-regular new board, the provisional flux is the negative of
```
F = sum over ξ_j=0 of |Y_j|(1 + [|Y_j|>a_n]).
```
For any one or two specified rows conditioned to be zero in ξ, their scores divided by sqrt(n/3) converge to independent standard normals, uniformly in rows and DRT cores: independent summands are bounded, and SS^T=nI−J gives the covariance after removing the at most two specified columns as I+O(1/n). The triangular-array characteristic functions converge by the quadratic expansion, uniformly at fixed arguments; fourth moments stay bounded by direct expansion of independent centered sums.

Consequently the signs and median split make each of the six category counts N_b have mean n/6+o(n) and variance o(n²). For rows with nonzero ξ_j the fan-1 assignment depends only on ξ_j; for the other categories their zero-indicators have independent weights, and conditional two-row convergence factors the category indicators. The zero-score tie and median boundary vanish in probability by the continuous limiting law. The same two-row calculation with fourth-moment truncation shows Var(F)=o(n³) and
```
E[F]/n^(3/2) → (2/(3√3)) E |Z|(1+[|Z|>Φ^−1(3/4)])
            = 4(φ(0)+φ(Φ^−1(3/4)))/(3√3).
```
Let μ=E[F], and let τ_b be the six exact integer target counts for legal near-equal fan sizes and signed totals (0,0,1). Minimize the conditional expectation of (F−μ)²+n Σ_b(N_b−τ_b)² by fixing one coordinate at a time. Each branch has positive probability, so a minimum is no larger than the weighted parent. The initial expectation is o(n³); the output has F≥μ−o(n^(3/2)) and category errors o(n). Reassign those o(n) rows to the exact counts. For r changed rows, the fan differences have norm O(sqrt(r)); using ||S||=sqrt(n) against fan norms O(sqrt(n)), the flux changes by O(n sqrt(r)). It is thus o(n^(3/2)), while the other terms at the final exact counts equal 11n²/24+O(n). This yields the stated gain.

## Exact conditional queries by weighted rectangles

At every prefix these second-moment calculations consist of a sum of one-row and two-row terms. Temporarily pin any still-unknown pair of distinguished coordinates, with at most nine weighted cases. In any case the remaining two scores are fixed shifts of (U+V,U−V), where U,V are independent biased ternary sums: multiply each remaining variable by the first of its two signs and partition by whether the signs agree. The biased law is sign symmetric. For a,b variables in the two groups, the integer weight at unshifted scores x,y is
```
W(x,y)=p_a((x+y)/2) p_b((x−y)/2),
p_m(k)=[z^k](z^−1+4+z)^m,
```
zero when a preimage is not integral or lies outside its support. The denominator is 6^(a+b). Put four 2D cumulative tables over the integer score grid for W, xW, yW and xyW. Each needs O(n²) integer operations. The score functions in a two-row potential term, once distinguished coordinates are pinned, are indicators or affine functions on constantly many intervals. Their product on each rectangle is a linear combination of 1,x,y,xy. Shifts move query endpoints and change the coefficients, not the tables. Four-corner differences therefore give each conditional two-row term in O(1) integer operations once the sizes and shifts are known.

At one prefix depth, after pinning the candidate coordinate and at most two distinguished coordinates, the remaining total a+b has at most three possible consecutive values. This requires O(n) tables of size O(n²), made in O(n³) operations and discarded after the current decision. Group sizes and shifts for each of O(n²) row pairs can even be recomputed by a scan of O(n) coordinates, still costing O(n³) per decision; the three candidate values and nine pin cases are constants. One-row terms, including F_j², use a direct O(n) scan each. The exact rationals can share a denominator, using powers of six and the fixed rational μ. All coefficient sizes are O(n) bits; the stated operation bound is not a bit-time bound. No sample of a rare full legal fan is required.

## Exact replay

The shift-and-rectangle arithmetic is checked against direct weighted enumeration of the two factor sums for 20,412 cases, including empty groups, zero scores and integer thresholds. The asymptotic guarantee follows from the proof above, not from this finite check.

```js
const law=[[1n]];
for(let m=1;m<=8;m++){
 let h=Array(2*m+1).fill(0n);
 law[m-1].forEach((w,i)=>{h[i]+=w;h[i+1]+=4n*w;h[i+2]+=w;});law.push(h);
}
const f=(z,t)=>Math.abs(z)*(1+ +(Math.abs(z)>t));
const cuts=t=>[[-100,-t-1,-2],[-t,-1,-1],[0,t,1],[t+1,100,2]];
let checks=0;
for(let a=0;a<=6;a++)for(let b=0;b+a<=8;b++){
 const m=a+b,L=2*m+2;
 const P=Array.from({length:4},()=>Array.from({length:L},()=>Array(L).fill(0n)));
 const W=[];
 for(let u=-a;u<=a;u++)for(let v=-b;v<=b;v++){
  const x=u+v,y=u-v,w=law[a][u+a]*law[b][v+b];W.push([x,y,w]);
  [1,x,y,x*y].forEach((g,k)=>P[k][x+m+1][y+m+1]+=w*BigInt(g));
 }
 for(const p of P)for(let i=1;i<L;i++)for(let j=1;j<L;j++)p[i][j]+=p[i-1][j]+p[i][j-1]-p[i-1][j-1];
 const rect=(p,x1,x2,y1,y2)=>{
  const a=Math.max(-m,x1)+m,b=Math.min(m,x2)+m,c=Math.max(-m,y1)+m,d=Math.min(m,y2)+m;
  return a>b||c>d?0n:p[b+1][d+1]-p[a][d+1]-p[b+1][c]+p[a][c];
 };
 for(let s=-4;s<=4;s++)for(let t=-4;t<=4;t++)for(let h=0;h<=5;h++){
  let q=0n;
  for(const [l,r,c] of cuts(h))for(const [L,R,d] of cuts(h)){
   const [A,B,C,D]=P.map(p=>rect(p,l-s,r-s,L-t,R-t));
   q+=BigInt(c*d)*(D+BigInt(t)*B+BigInt(s)*C+BigInt(s*t)*A);
  }
  const brute=W.reduce((z,[x,y,w])=>z+w*BigInt(f(x+s,h)*f(y+t,h)),0n);
  if(q!==brute)throw Error("rectangle mismatch");checks++;
 }
}
console.log(checks);
```
