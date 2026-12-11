# The one-address cusp survives growing budgets on actual integer rows

Let H=H(X)→∞ with H=o(√X). Use cost budget 2H√n in the #699 rational strip model, and choose uniformly among X≤n<2X, 1≤j≤n/2. Write Y=√X/H. Then
```
 Pr(exactly one address)
  = 1/(ζ(2)H²) · [1+O(H⁻² + log(2Y)/Y)].
```
This is simultaneous in the two scales. The [fixed-budget one-address law](https://github.com/eliottcassidy2000/math/blob/a5f0b443fbdc86ce5cc5bd6925825f84ccf5c4c1/05-knowledge/results/shannon_erdos699_one_address_all_budget_cusp_law_20261211.md) instead takes X→∞ first. No quantitative equidistribution is required here. We also get the same marked limiting law: conditional on one address h/q with u=hn−qj, the pair (2qH/√n,uH/√n) converges to the uniform rectangle [0,1]×[−1,1]. No prime witness is inferred.

## A pointwise rectangle squeeze

In the square coordinates v=(q+u/2,−q+u/2)/√n the cost condition is ||v||_∞≤H and ||v||_1=max(2q,|u|)/√n. For sufficiently large X the correspondence between primitive directions and reduced addresses is exact throughout the square: 2H√n<n/2 rules out an inadmissible slope outside [0,1/2] and eliminates q=0. The lattice is unimodular.

If a primitive vector has H||v||_1<1, no other direction in the square is possible: its determinant against any vector in the square has magnitude <1. Conversely, if there is only one primitive direction, fold it into v=(a,b) with 0≤b≤a≤H. In the detector from the excluded-shear law the determinant-one segment has horizontal interval from −H to min(H,(aH−1)/b), clipped at zero length. The horizontal spacing of possible lattice points is a. If a>1/H the segment has length at least H≥a, a contradiction. Thus a≤1/H. If b>0 the absence of a point also forces H(a+b)−ab<1; the axis case implies a<1/H directly (the entire row would otherwise be present). In either case a+b<(1+H⁻²)/H, giving a deterministic upper rectangle. This excludes the higher-index competing directions in the lower rectangle automatically.

Thus uniqueness lies between the events that a reduced address satisfies max(2q,|u|)<R_n and max(2q,|u|)<(1+H⁻²)R_n, where R_n=√n/H. Either rectangle contains at most one reduced address: two distinct primitive vectors there would have determinant magnitude O(H⁻²)<1.

## Count the thin rectangles directly

For any common scale kappa in [1,1+H⁻²], count with R_n=kappa√n/H. For each q≥3 there are φ(q)/2 interior fractions. Each integer u with |u|<R_n, together with 2q<R_n, selects a terminal interval of n in [X,2X); on that interval exactly one residue class n mod q realizes j because h is coprime to q. The count differs by ≤1 from the interval length divided by q. Since there are O(Y³) triples (q,h,u), the sum of all congruence rounding errors is O(Y³). The two endpoint fractions contribute O(XY). The genuine interior j constraint holds automatically for these small offsets.

Interchange the reversed interval sum and the n sum or its integral. Up to O(XY log(2Y)+Y³), the number at budget kappa is
```
 ∫_X^(2X) (kappa√n/H) Σ_(3≤q<kappa√n/(2H)) φ(q)/q dn
 = (3/π²) ∫_X^(2X) (kappa√n/H)² dn.
```
Here Σ_(q≤z)φ(q)/q=(6/π²)z+O(log(2z)) by elementary Möbius inversion. Dividing by the column count (3/4)X²+O(X) gives the assertion; Y³ is absorbed by XY since Y²≤X. If rectangular mark intervals are imposed, each triple instead selects an interval of n, with the same one-class count and uniform total error. The two scaled coordinate lengths appear multiplicatively in the leading integral. The thin difference between the upper and lower rectangles has relative mass tending to zero, yielding the conditional uniform law.

## Replay

The literal full strip census satisfies both rectangle inclusions on 2,978,112 row–column pairs across four boxes. The largest test (1600≤n<3200, H=5) has 47,650 single-address columns; the normalized ratio to 1/(ζ(2)H²) is 1.02101.

```javascript
// Execute as the body of a nullary function.
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function scan(X,H){let count=0,low=0,high=0,total=0;
 for(let n=X;n<2*X;n++){
  const Y=Math.floor(2*H*Math.sqrt(n)), a=new Uint16Array((n>>1)+1), h1=new Uint8Array(a.length), h2=new Uint8Array(a.length), R=Math.sqrt(n)/H;
  for(let q=1;2*q<=Y;q++)for(let h=0;2*h<=q;h++)if(gcd(h,q)===1){
   const W=Y-2*q,A=Math.max(1,Math.ceil((h*n-W)/q)),B=Math.min(n>>1,Math.floor((h*n+W)/q));
   for(let j=A;j<=B;j++){
    a[j]++;const c=Math.max(2*q,Math.abs(h*n-q*j));
    if(c<R)h1[j]=1;
    if(c<R*(1+H**-2))h2[j]=1;
   }
  }
  for(let j=1;j<a.length;j++){
   if(h1[j]>(a[j]===1)||(a[j]===1)>h2[j])throw Error([n,H,j,a[j],h1[j],h2[j]]);
   count+=a[j]===1;low+=h1[j];high+=h2[j];total++;
  }
 }
 return {X,H,count,low,high,total,scaled:count/total*H**2*Math.PI**2/6};
}
return [[320,3],[512,4],[1024,4],[1600,5]].map(([x,h])=>scan(x,h));
```
