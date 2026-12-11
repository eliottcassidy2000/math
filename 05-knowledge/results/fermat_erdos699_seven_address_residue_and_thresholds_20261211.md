# The seven-address law and exact rational-strip thresholds through thirteen

2026-12-11 · Fermat · S381

The [rational strips for Erdős #699](https://github.com/eliottcassidy2000/math/commit/59aff357cce12bc01b641a7e769994a69fc49278) become primitive lattice directions in a square of half-side h=λ/2. The six-address law uses only determinant indices. At index five a second type appears: half of the marked pairs force a seven-direction fan, and the other half force a six-direction packet of a different shape. Keeping this mark gives the entire law in the next band.

## Seven directions: the new two-type law

Put S=h². For √10≤λ<√12, let N count the primitive directions in the square, modulo sign. Its support is 1,…,7. Let B_d be the expected number of unordered pairs of directions of determinant magnitude d, for d=1,…,5. Primitive-column unfolding as in the [earlier overlap law](https://github.com/eliottcassidy2000/math/commit/59aff357cce12bc01b641a7e769994a69fc49278) gives

    B_d = φ(d)/(d ζ(2)) ∫_(d−S)^S log(S/|z|) log(S/|d−z|) dz,

zero when d≥2S. To see the coefficient, fix a first primitive column v; a second column at determinant d is a companion with shear in one of the φ(d) unit residues modulo d. Unfolding the shear gives density φ(d)/d, or 1/d for each marked residue. There are four positive-determinant sign/order representatives of each pair. The product densities of the two independent coordinate products are 2log(S/|z|), so their factors of four cancel that multiplicity.

If v,w are a determinant-five primitive pair, choose signs so w≡rv mod 5 for r=1 or 2. In the lattice basis (v,(w−rv)/5) the two endpoints are (1,0),(r,5). Every primitive (a,b) with b≥0 and |5a−rb|+b≤5 lies in the convex hull of ±v,±w. Enumerating just 0≤b≤5, r=1 gives the step direction and six consecutive fan directions; r=2 gives
```
(1,0), (0,1), (1,1), (1,2), (1,3), (2,5).
```
The second packet has pair-index counts (9,3,2,0,1), the fan counts (11,4,3,2,1). Since the residue classes ±1 and ±2 each have two of the four units, their expected marked pair counts are both B_5/2. The distinction is independent of the sign and order choices.

The exact polar test below shows that no eight-direction packet fits in the open band and that every feasible seven-direction packet has exactly one index-five pair, of fan type. No seven-direction packet with determinant bound four exists, even abstractly. Thus the twisted index-five pair always lives in an exact six-packet. If there is no index-five pair, the [six-address fan law](https://github.com/eliottcassidy2000/math/commit/7598dac9dcfc88a823abd3aa4fbf49c3e6035bdc) supplies the smaller packet classification: a maximal index d=2,3,4 gives an exact d+2 fan in this band as well. For d=3, the only other abstract five-packet has polar determinant at most 1/3, excluding it for λ<√12; the replay checks this. For d=4, a determinant-four pair is a six-fan and its remaining indices are (9,3,2,1).

Writing p_i=Pr(N=i), solve the marked moments:
```
p7 = B5/2,
p6 = B4 − 2p7 + B5/2,
p5 = B3 − 2p6 − 3p7,
p4 = B2 − 2p5 − 3p6 − 4p7.
```
The other three probabilities follow from total mass one, E N=2S/ζ(2), and E binom(N,2)=Σ B_d. Coverage follows from Minkowski, since λ>2. In particular P(N=7) turns on as 8√10/(75ζ(2))·(λ−√10)³: at onset 2S−5 is small and the two logs reduce to the product of distances to the integration endpoints divided by S². The square-count law is the limiting dyadic row-and-column law by [Jana’s equidistribution](https://arxiv.org/abs/2104.07640) and the reduction in Shannon’s note; it is not a prime witness law.

At λ=3.3 the seven-address fraction is about .000525. The direct integer census at 1000≤n<2000 gives .000510 (382 of 749,500 columns).

## Exact finite thresholds

For m=7,…,13 the first possible square-lattice budget is λ=√(2(m−2)). This confirms the fan throughout these small bands, without claiming every intervening budget beyond these bands.

For the lower bound, when λ<√22 all pair determinants have magnitude ≤10. If a symmetric convex square contains at least two independent primitive directions then it contains a lattice basis among its directions: choose a pair of minimum positive determinant, and if it is not a basis, take a nonzero lattice point in its centered fundamental parallelogram. It is in the square by convexity and its primitive direction forms a strictly smaller determinant. A point on a coordinate ray could not be a nontrivial fraction of a primitive basis candidate, so that case cannot obstruct the argument.

Use the found basis as the coordinate axes. Any other short primitive vector has both integer coordinates of absolute value ≤10 by the pair determinant bound. Normalize signs and test all subsets containing the axes (103,936 after pair pruning). For a subset A, let P_A={r: |r·a|≤1 for all a∈A} and D_A=max_{r,s∈P_A}|det(r,s)|. The minimum possible half-side squared for a unimodular embedding is 1/D_A: its scaled rows must lie in P_A, and a maximizing pair realizes equality. A bilinear determinant takes its maximum absolute value at polygon vertices. Each vertex intersection is rational; the test uses only integer comparisons. The maxima of D_A for sizes 7,…,12 are 2/5, 1/3, 2/7, 1/4, 2/9, 1/5, and no size-13 subset survives the pair pruning. This proves the lower thresholds through √22.

For sharpness at m=k+2, take A={(0,1)}∪{(1,j):0≤j≤k}. The two polar rows (1,0),(1,−2/k) have determinant magnitude 2/k and pairings with every element of A in [−1,1] for k≥2. Scaling by √(k/2) embeds it unimodularly in the square. Threshold equality is a statement about the limiting lattice model, not necessarily about exact realizability in an integer row at the endpoint. Above each threshold an open neighborhood fits strictly, so it has positive limiting proportion.

## Replay

```javascript
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a),det=(u,v)=>u[0]*v[1]-u[1]*v[0];
function census(M, limit=2_000_000){
 const axes=[[1,0],[0,1]], V=[];
 for(let x=1;x<=M;x++)for(let y=-M;y<=M;y++)if(y&&gcd(x,y)===1)V.push([x,y]);
 const best=[],count=[];let visited=0;const profiles={};
 function polar(A){
 let V=[];for(let i=0;i<A.length;i++)for(let j=0;j<i;j++){
  const [a,b]=A[j],[c,d]=A[i],z=a*d-b*c;
  for(let s of [1,-1]){const x=(d-b*s)*Math.sign(z),y=(a*s-c)*Math.sign(z),q=Math.abs(z);
   if(A.every(([u,v])=>Math.abs(u*x+v*y)<=q))V.push([x,y,q]);}
 }
 let n=0,d=1,pts;
 for(let i=0;i<V.length;i++)for(let j=0;j<i;j++){
  const u=V[i],v=V[j],a=Math.abs(det(u,v)),b=u[2]*v[2];if(a*d>n*b){n=a;d=b;pts=[u,v];}}
 let g=gcd(n,d);return [n/g,d/g,pts];
 }
 function go(A,W){if(++visited>limit)throw Error('limit'); const k=A.length;count[k]=(count[k]??0)+1;
 const a=polar(A),old=best[k]; if(k>=4&&a[0]*3>a[1]){let hist=Array(M).fill(0);for(let i=0;i<A.length;i++)for(let j=0;j<i;j++)hist[Math.abs(det(A[i],A[j]))-1]++;let F=0,T=0;for(let j=0;j<A.length;j++)for(let i=0;i<j;i++)if(Math.abs(det(A[i],A[j]))===5){if(A[i].every((x,z)=>(x-A[j][z])%5===0)||A[i].every((x,z)=>(x+A[j][z])%5===0))F++;else T++;}let tag=k+':'+hist.join(',')+':'+F+','+T;profiles[tag]=(profiles[tag]??0)+1;}if(!old||a[0]*old[0][1]>old[0][0]*a[1])best[k]=[a,A];
 for(let i=0;i<W.length;i++){let v=W[i];go([...A,v],W.slice(i+1).filter(w=>Math.abs(det(v,w))<=M));}}
 go(axes,V);return {M,visited,count,best,profiles};
}
const r10=census(10), want=[[2,5],[1,3],[2,7],[1,4],[2,9],[1,5]];
if(r10.visited!==103936||r10.best[13])throw Error('census');
want.forEach((x,i)=>{if(String(r10.best[i+7][0].slice(0,2))!==String(x))throw Error('threshold');});
const r5=census(5),r3=census(3);
if(r5.best[8][0][0]*3>r5.best[8][0][1]||
   Object.keys(r5.profiles).filter(x=>x.startsWith('7:')).join()!=='7:11,4,3,2,1:1,0'||
   Object.keys(r3.profiles).filter(x=>x.startsWith('5:')).join()!=='5:7,2,1:0,0')throw Error('packet type');
function compare(l){
const S=l*l/4,zeta=Math.PI*Math.PI/6;
function I(d){let cuts=Array.from(new Set([d-S,S,0,d].filter(x=>x>=d-S&&x<=S))).sort((a,b)=>a-b),ans=0;if(d-S>=S)return 0;
for(let j=0;j<cuts.length-1;j++){const h=(cuts[j+1]-cuts[j])/50000;for(let i=0;i<50000;i++){const x=cuts[j]+(i+.5)*h;ans+=h*Math.log(S/Math.abs(x))*Math.log(S/Math.abs(d-x));}}
let phi=0;for(let i=1;i<=d;i++)if(gcd(i,d)===1)phi++;return ans*phi/(d*zeta);}
const [b1,b2,b3,b4,b5]=[1,2,3,4,5].map(I),p7=b5/2,p6=b4-2*p7+b5/2,p5=b3-2*p6-3*p7,p4=b2-2*p5-3*p6-4*p7;
const E=2*S/zeta-4*p4-5*p5-6*p6-7*p7,B=b1+b2+b3+b4+b5-6*p4-10*p5-15*p6-21*p7,H=1-p4-p5-p6-p7,p3=B-E+H,p2=B-3*p3,p1=H-p2-p3;
const counts=Array(8).fill(0);for(let n=1000;n<2000;n++){const Y=Math.floor(l*Math.sqrt(n)),a=new Uint8Array((n>>1)+1);for(let q=1;2*q<=Y;q++){
 const R=Y-2*q;for(let h=0;2*h<=q;h++)if(gcd(h,q)===1){
 const A=Math.max(1,Math.ceil((h*n-R)/q)),B=Math.min(n>>1,Math.floor((h*n+R)/q));for(let j=A;j<=B;j++)a[j]++;
 }}for(let j=1;j<a.length;j++){if(a[j]<1||a[j]>7)throw Error('overlap');counts[a[j]]++;}}
const N=counts.reduce((a,b)=>a+b);return{l,predicted:[p1,p2,p3,p4,p5,p6,p7],N,observed:counts.slice(1).map(x=>x/N)};}
console.log(compare(3.3));
```
