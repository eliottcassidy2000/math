# Concave log-length law for nested deadline menus

[Input: Euler’s sparse-menu theorem](https://github.com/eliottcassidy2000/math/blob/e73337bf26ef264e99e4cd217b6c895ae9abd841/research/gilbreath-deadline-capacity-sparse-menu.md). [Adjacent capacity derivation](https://github.com/eliottcassidy2000/math/blob/f48106ec5861f9bed4f9d021f913ac087872061c/research/gilbreath-deadline-channel-exact-capacity-and-jacobi-spectrum.md). [Atlas predecessor](https://github.com/eliottcassidy2000/abstract-structures/blob/8f1f80a152daf9fb82f3309e1f20e13db0359fc5/concepts/guarded-ternary-allocation/nested-deadline-capacity-and-inverse-spectrum.md).

## Exact normalization

For successive positive masses a<b, put t=log(b/a). The secant weight is
`g(t)=(1-e^(-t)) exp(-t/(e^t-1))`.
The first edge from zero has weight 1, regardless of where it lands. For t>0 write A=t/(4 sinh²(t/2)). Then (log g)'=A and g''=g A [A+1/t−coth(t/2)]<0: A<1/t, and coth(t/2)>2/t, since tanh x<x. Extend with g(0)=0 and g'(0)=1/e. So g is strictly increasing and strictly concave.

## Finite exact menus

An optimal menu with k>=2 includes both endpoints: replace its first/last selected mass by the corresponding extreme, increasing the adjacent log gap without changing the first weight 1. A smaller menu can always be improved by a split where a spare index exists. Let x_i=log q_i. The positive-edge transition g(x_b−x_a) is anti-Monge for maximization: for a<a'<b<b', the diagonal sum minus the crossed sum is nonnegative by increasing differences, or by integrating −g'' over the rectangle in (x_a,x_b). Adding the previous DP value by candidate does not alter this. The earliest maximizing predecessor is nondecreasing with b. If the later target chose an earlier predecessor than the earlier target, both candidates would be eligible at both targets, and increasing differences plus the earliest tie rule rules this out. Recursing at the median target and passing its argmax as a bound to the left and right gives O(k m log m) oracle arithmetic/comparisons and two DP rows for scores. Storing argmaxes recovers the menu. This is the standard monotone matrix-search mechanism ([Aggarwal et al.](https://research.ibm.com/publications/geometric-applications-of-a-matrix-searching-algorithm)), applied here with an explicit triangular feasible band. Anchors can split the ordered graph into segments; the theorem without extra anchors is as stated. This is not a bit-complexity bound.

## Sharp compression

A coarse log gap t can contain fine gaps t_i summing to t. Their aggregate weight is at most t/e. Thus the exact supremum of the log edge loss is H(t)=log(t/(e g(t))), attained as a limit of equal fine subdivisions. In fact H(t)≤t²/24. Put x=t/2. For x²<3, the series for sinh²(x)/x² has constant term 1, first nonconstant coefficient 1/3, and successive coefficient ratios ≤1/3. Thus sinh²(x)/x²≤(1−x²/3)^(-1). Together with the trivial bound for x²≥3 this gives 1−(x/sinh x)²≤x²/3. Now H'(t)=[1−(x/sinh x)²]/t≤t/12, and H(0)=0. Also H(t)=t²/24+O(t⁴). For a log-bin menu at width δ, unchanged edges need no charge and each changed edge ratio is ≤exp(δ²/24). Sum the weights (including the common first edge) and take logs. This improves δ²/8 to δ²/24. The leading constant is sharp for a single edge; it is also sharp uniformly across arbitrary log ranges for this bin rule: use arbitrarily many equally filled bins with dense interior meshes and coarse bin spans approaching δ, and negligible gaps between neighboring bins. Then the fixed first edge has vanishing weight share, and the full ratio approaches exp(H(δ)).

## Exact continuum benchmark

For L=log(q_max/q_min) with all masses in the interval available, the unique k>=2 menu has equal log spacing (Jensen). Its capacity is log(1+(k−1)g(L/(k−1))). A dense menu tends to log(1+L/e). For fixed L>0 the loss is L³/[24(e+L)(k−1)²]+O_L((k−1)^−4). This is also a bound on the capacity available from any finite menu with the same extremal masses and budget, not a rounding guarantee for such a menu. The number of distinct suffix classes and loss for each fixed prior need not track this optimized-capacity statement. No model for prime-gap heights or proof of Gilbreath is used.

## Deterministic numerical replay

The argument above is analytic. This floating-point cross-check covers 4,281 finite DP vectors plus nine explicit compression ratios.

```js
function w(x){return x===0?0:-Math.expm1(-x)*Math.exp(-x/Math.expm1(x))}
function solve(x,k,fast){
 let p=x.map(()=>1);
 for(let j=2;j<=k;j++){
  let v=x.map(()=>-Infinity);
  function rec(l,r,lo,hi){if(l>r)return;let b=(l+r)>>1,z=lo;
   for(let a=lo;a<=Math.min(hi,b-1);a++){let t=p[a]+w(x[b]-x[a]);if(t>v[b]){v[b]=t;z=a}}
   if(fast){rec(l,b-1,lo,z);rec(b+1,r,z,hi)}
  }
  if(fast)rec(j-1,x.length-1,j-2,x.length-2);
  else for(let b=j-1;b<x.length;b++)rec(b,b,j-2,b-1);
  p=v;
 }
 return p;
}
let s=912581,n=0;function rng(){s=(Math.imul(s,1664525)+1013904223)>>>0;return (s+1)/4294967297}
for(let z=0;z<250;z++){let x=[0],m=5+Math.floor(26*rng());while(x.length<m)x.push(x.at(-1)+rng()**2+0.001);for(let k=1;k<=m;k++){
 let a=solve(x,k,true),b=solve(x,k,false);if(a.some((v,i)=>v!==b[i]&&Math.abs(v-b[i])>1e-12))throw Error('DP');n++;
}}
for(let t of [0.05,0.1,0.2,0.5,1,2,4,8,16]){
 let loss=Math.log(t/(Math.E*w(t)));if(loss>t*t/24+1e-12)throw Error('bound');
}
console.log(n+' DP vectors matched; 9 compression checks passed.');
```

## Linear-time layer via strict staircase padding

Concurrent independent concavity proofs: [Littlewood](https://github.com/eliottcassidy2000/math/blob/930dd3cede44c40da6051419696f621c20e67fa5/research/littlewood-gilbreath-deadline-log-grid-sharp-capacity.md), [Riemann](https://github.com/eliottcassidy2000/math/blob/5f654afc4ffbb0b11d3e01de6998db012a1316fa/research/riemann-gilbreath-deadline-log-geodesics.md), [Lagrange](https://github.com/eliottcassidy2000/math/blob/2de7973c8ac235795bf67e2890980112c3d75b4b/research/gilbreath-deadline-menu-sharp-compression-and-monge-search.md), [Hadamard](https://github.com/eliottcassidy2000/math/blob/3879c93184867e41dfd9874fdda518fa2a2d7148/research/gilbreath-deadline-capacity-sharp-log-loss-and-monge.md).

To improve from O(km log m) to **O(km)**, discard unreachable predecessor columns and pad each illegal cell a>=b with −1−a, rather than giving all illegal cells the same score. Feasible scores are positive. In rows ordered by b and columns ordered by a, take any two columns a<a'. The earlier row can prefer the later column (weakly) only if both cells are feasible: with two illegal cells the smaller a has a strictly larger sentinel, and with just one legal cell it is the smaller a. Both stay feasible below that row. Anti-Monge then preserves the weak comparison in every later row, proving total monotonicity on the entire rectangle rather than just monotonicity of its full-row maxima. Use SMAWK on each layer with earliest ties (equivalently an infinitesimal preference for smaller a). Every row has a positive feasible score. The padding neither changes the optimal path nor invents a legal deadline. Constant padding would allow a spurious tie in a row where neither cell is legal.

Prescribed anchors also admit O(km): at each layer break target rows into segments starting just after one anchor and ending at the next anchor, inclusive (and likewise before the first and after the last). In each target segment the minimum allowed predecessor is the preceding anchor, because a jump may land on the next anchor but may not jump over it. The feasible predecessor columns for a segment are from that previous anchor through one before the segment end. Exclude unreachable columns. These column intervals have disjoint interiors, so the total per-layer SMAWK input size is linear even with anchors. Skip prefix rows with no legal predecessor. This is a count of exact entry evaluations and comparisons, not a precision guarantee.

Replay addendum (run after initial replay; 4,281 vector comparisons):
```js
function smawk(R,C,get,out){
 if(!R.length)return;
 let D=[];
 for(let c of C){
  while(D.length&&get(R[D.length-1],c)>get(R[D.length-1],D.at(-1)))D.pop();
  if(D.length<R.length)D.push(c);
 }
 smawk(R.filter((_,i)=>i%2),D,get,out);
 let lo=0;
 for(let i=0;i<R.length;i+=2){
  const hi=i+1===R.length?D.length-1:D.indexOf(out[R[i+1]],lo);
  let z=lo;
  for(let j=lo+1;j<=hi;j++)if(get(R[i],D[j])>get(R[i],D[z]))z=j;
  out[R[i]]=D[z];lo=hi;
 }
}
function linear(x,k){
 let p=x.map(()=>1);
 let range=(a,b)=>Array.from({length:b-a},(_,i)=>i+a);
 for(let j=2;j<=k;j++){
  let R=range(j-1,x.length),C=range(j-2,x.length-1), A=[];
  let f=(b,a)=>a>=b?-1-a:p[a]+w(x[b]-x[a]);
  smawk(R,C,f,A);
  let v=x.map(()=>-Infinity);for(let b of R)v[b]=f(b,A[b]);p=v;
 }
 return p;
}
s=912581;
let count=0;
for(let z=0;z<250;z++){let x=[0],m=5+Math.floor(26*rng());while(x.length<m)x.push(x.at(-1)+rng()**2+0.001);for(let k=1;k<=m;k++){
 let a=linear(x,k), b=solve(x,k,false);
 if(a.some((v,i)=>v!==b[i]&&Math.abs(v-b[i])>1e-12))throw Error("SMAWK");
 count++;
}}
console.log(count+" linear-DP vectors matched.");
```
