# Two marked wheel margins need a joint staircase bank

**PROVED** for the finite wheel-edit model with disjoint fixed landmark spans, two independently marked sign words, and two lower quotas. This extends [Ramanujan's disjoint one-margin inverse](https://github.com/eliottcassidy2000/math/blob/9b3757e4d413f2db1cabed7d07143fc603b85877/research/ramanujan_gilbreath_multi_span_symbolic_radius_envelopes.md). Unlike the [fixed-phase crossing-span inverse](https://github.com/eliottcassidy2000/math/blob/9ff3b7b35892a565198fc79569a8f419a282eaa1/research/gilbreath_fixed_wheel_word_overlapping_span_symbolic_radius_by_flow_slopes_20261214.md), internal wheel words remain unknown. Unlike the [three-span phase obstruction](https://github.com/eliottcassidy2000/math/blob/513bd873c57af2adf9e2b48f508d37f6a3b791db/research/gilbreath_three_landmark_spans_pairwise_wheel_compatibility_not_global_20261214.md), the two marks can conflict even after a single wheel class has been fixed.

## Exact four-bank interface

Fix a wheel W (a square-free product of odd primes) and the same omissions across the tape. Each original positive half-gap d_i receives an integer edit e_i in [max(-k,1-d_i),k]. Each fixed landmark span has zero total edit. Each word marks one set of drivers; its coordinate is the sum of edits in that set. A full ± signed sum is twice that coordinate under zero total. Allow marks to overlap, differ between spans, or be absent. Check unedited labels between spans separately.

Choose residue classes of edits inside one span, checking every label via its baseline plus twice the prefix edit residue. Group the drivers by the four membership patterns 00,01,10,11 of the two marks. Then each group total z_j independently fills one W-step interval [l_j,u_j]. The combined tape is feasible exactly when zero is on the total rail between the summed endpoints. The phase returns to its original value at the far landmark, independent of the selected z_j.

For lower quotas, every attainable point (x,y)=(z_10+z_11,z_01+z_11) is weakly dominated by a point on one W-step segment. Increase z_11 by transferring wheel steps from any other bank; this never worsens either coordinate. Once it is as high as possible, decrease z_00 as far as possible by transferring to either single-membership bank, again without worsening either coordinate. Hence we may fix
```
p = min(u11, -l00-l01-l10)
z = max(l00, -p-u01-u10)
K = -p-z
U = p + min(u10,K-l01)
V = p + min(u01,K-l10)
C = 2p + K
```
at z_11=p and z_00=z. All extrema used here are on their respective rails because the total residue is zero. The residual split z_10+z_01=K is an intersection of two W-step intervals. It gives exactly x+y=C with C−V≤x≤U and x≡U (mod W). Conversely every point of the segment is realized by group totals and then by driver edits. This is a complete *dominance* interface, not a projection for equality quotas.

Segments from separate spans Minkowski-add: their descriptors (U,V,C) simply add, retaining the common W step. Joining all possibilities is therefore an additive dynamic program on triples. For a final triple, round the two requested lower marks up to the rails of U,V, yielding a,b. The exact joint test is a≤U, b≤V, a+b≤C. In particular maximizing marks separately drops C. Keeping a predecessor for each discrete state, and distributing the chosen point first across the span segments and then across intervals, recovers one coherent tape.

## Numerical-radius-independent search

At fixed radius, a chain state keeps the eight endpoints for the four groups, rounding each driver interval to any W residue and checking the label. Equal tuples have the same phase (from the lower sums) and identical continuations. At any one layer the unrounded group endpoints are common references. Each rounded group endpoint differs from its reference by at most (#drivers in group)(W−1). Thus there are polynomially many eight-tuples in n and numerical W. Compare (U,V,C) to the same formulas on unrounded endpoints, whether or not those formal endpoints are feasible. The Lipschitz errors in each coordinate are O(rW) for a span of r drivers; across any prefix of spans the errors add to O(nW). So the triple DP also has polynomially many states, without enumerating their actual point sets. No wheel phase word or tuple of local witnesses must be enumerated. Running separately over all CRT omission vectors costs at most W choices.

For symbolic inversion use k=Wq+W−1, then refine only the first winning block. If H is the sum of original half-gaps, no new feasible tape appears beyond k=H, so q=floor(H/W) is a sufficient test at the top. For fixed omissions the decision test is monotone in q. Represent all endpoints and triple coordinates as affine expressions in q *on the currently selected execution branch*. Their slopes are multiples of W; residue checks and rail rounding therefore depend only on intercepts. List merging and deduplication may be implemented by comparison sorting. Every branch, including lower saturation, is an affine sign test, so has at most three sign intervals on the integers.

Keep an integer interval [L,R] containing the unknown least successful q, starting with [0,floor(H/W)] after confirming its right endpoint. At each symbolic comparison, split only at its (at most two) sign-change boundaries. An ordinary decision at the integer just before each boundary selects the correct side for the unknown optimum. Continue on that side; all previous decisions remain valid throughout. At termination the symbolic run has the same output throughout the surviving interval, whose right endpoint is feasible, so its left endpoint is the first successful block. If the fixed-radius comparison algorithm costs T operations, the simulation costs O(T²)+O(T log W) arithmetic operations including final refinement. Bit complexity depends on the input lengths. This generic comparison trick also applies to the [nested single-mark quota decoder](https://github.com/eliottcassidy2000/math/blob/dc253b060846376964a340b1d1b0299eacacc22a/research/gilbreath_laminar_fixed_span_wheel_decoder_20261214.md); its sums, max/min, rounded quotas and tuple equalities have the same affine comparison rule. No new claim about nested or crossing *two-mark local* quotas is made here.

## Hostile tests and scope

Take the fixed span with d=(1,1,3), initial label 0, omit residue 1 mod 7, and mark the first driver in one word and the second in the other. At radius 1, (2,1,2) and (1,2,2) each meet one unit quota. Meeting both at any radius forces (2,2,1) by positivity and fixed total, but its label 8 hits the omitted class. Thus knowing both separate optima, even for one fixed wheel class, cannot certify a joint witness. For three marks, saturating the all-marked bank does not in itself give a one-dimensional interface: three single-mark banks competing for one unit give the three incomparable unit vectors, each on a different axis. A different interface is needed.

This uses the [four-bank binary square-matrix partition](https://github.com/eliottcassidy2000/math/blob/503e5c973040d05ddb611c6a727f6fdf2c6ed30d/research/heraclitus_gilbreath_sierpinski_radial_staircase_panel_moments_20261214.md) with an order change: two coordinates have singleton, intersection, and neither banks. The [two-port tournament counterexamples](https://github.com/eliottcassidy2000/math/blob/971e0f75fcbb9cb8d3d022956083dce9d2f18609/session203/twoport-digit-obstruction/PROOF.md) are a separate old example of lost joint feasibility. Here the missing data is explicit, C plus the rails, and restores exactly the joint threshold predicate. Neither connection realizes the new tape by consecutive primes or bounds the actual Gilbreath wall.

## Finite-exact replay

The JavaScript below tests first radii against exhaustive positive compositions in 2,400 seeded cases (408 finite), including fixed composite-wheel checks. A synthetic two-driver fixture independently tests least radius 10^12. Run the block with Node.js. Production arithmetic should use exact integers beyond the safe-JavaScript range; the fixtures stay inside it.

```js
// Run with Node.js or another modern JS engine.
const mod=(x,w)=>(x%w+w)%w, add=([a,b],[c,d])=>[a+c,b+d],
 neg=([a,b])=>[-a,-b], sub=(x,y)=>add(x,neg(y)), val=([a,b],q)=>a*q+b, C=b=>[0,b], zero=C(0);
const sum=x=>x.reduce(add,zero);
function decide(ds,bs,h0,W,omit,T,A,cmp) {
 const max=(x,y)=>cmp(x,y)>=0?x:y, min=(x,y)=>cmp(x,y)<=0?x:y;
 const residue=x=>mod(x[1],W), low=(x,r)=>add(x,C(mod(r-residue(x),W))), hi=(x,r)=>sub(x,C(mod(residue(x)-r,W)));
 const lex=(x,y)=>{for(let i=0;i<x.length;i++){let c=cmp(x[i],y[i]);if(c)return c;}return 0;};
 const uniq=A=>A.sort(lex).filter((x,i,B)=>!i||lex(x,B[i-1]));
 let h=h0,F=[[zero,zero,zero]];
 for(let s=0;s<ds.length;s++){
  if(omit(h))return false;
  let B=[Array(8).fill(zero)];
  for(let i=0;i<ds[s].length;i++){
   const d=ds[s][i],j=2*bs[s][i];h+=2*d;
   const L=max(neg(A),C(1-d)),V=[];
   for(const e of B)for(let r=0;r<W;r++){
    const l=low(L,r),u=hi(A,r);if(cmp(l,u)>0)continue;
    const b=e.slice();b[j]=add(b[j],l);b[j+1]=add(b[j+1],u);
    if(!omit(h+2*residue(sum([b[0],b[2],b[4],b[6]]))))V.push(b);
   }
   B=uniq(V);
  }
  const G=[];
  for(const [l0,u0,l1,u1,l2,u2,l3,u3] of B){
   if(residue(sum([l0,l1,l2,l3]))||cmp(sum([l0,l1,l2,l3]),zero)>0||cmp(sum([u0,u1,u2,u3]),zero)<0)continue;
   const p=min(u3,neg(sum([l0,l1,l2]))),z=max(l0,neg(sum([p,u1,u2]))),k=neg(add(p,z));
   G.push([add(p,min(u2,sub(k,l1))),add(p,min(u1,sub(k,l2))),add(sum([p,p]),k)]);
  }
  const D=uniq(G);F=uniq(F.flatMap(a=>D.map(b=>a.map((x,j)=>add(x,b[j])))));
  if(!F.length)return false;
 }
 return F.some(([a,b,c])=>{
   const t=low(C(T[0]),residue(a)),u=low(C(T[1]),residue(b));
   return cmp(t,a)<=0&&cmp(u,b)<=0&&cmp(add(t,u),c)<=0;
 });
}
function inverse(ds,b,h,W,omit,T) {
 const H=ds.flat().reduce((a,b)=>a+b,0),Q=Math.floor(H/W);
 function test(k){return decide(ds,b,h,W,omit,T,C(k),(a,b)=>val(sub(a,b),0));}
 function decision(q){return test(W*q+W-1);}
 if(!decision(Q))return Infinity;
 let l=0,r=Q, calls=0;
 const cmp=([a,b],[c,d])=>{
  const f=q=>a*q+b-c*q-d;if(l===r||a===c)return Math.sign(f(l));
  // Restrict the unknown minimum to a region where the affine sign is constant.
  const t=Math.floor((d-b)/(a-c));
  for(const j of [t,t+1])if(l<j&&j<=r){calls++;if(decision(j-1))r=j-1;else l=j;}
  if(Math.sign(f(l))!==Math.sign(f(r)))throw Error("symbolic branch");
  return Math.sign(f(l));
 };
 decide(ds,b,h,W,omit,T,[W,W-1],cmp);
 // On the remaining whole interval the comparison execution is constant,
 // and its right endpoint is known feasible. Its left endpoint is the minimum.
 let L=W*l,R=L+W-1;
 while(L<R){const k=Math.floor((L+R)/2);if(test(k))R=k;else L=k+1;}
 return L;
}
function brute(ds,b,h,omit,T){
 let F=[[0,0,0]];
 for(let s=0;s<ds.length;s++){
  const d=ds[s],H=d.reduce((a,b)=>a+b,0),base=h,G=[];h+=2*H;
  function go(i,R,u,v,k){
   if(omit(base+2*(H-R)))return;
   if(i===d.length){if(!R)G.push([u,v,k]);return;}
   for(let z=1;z<=R-d.length+i+1;z++){
    const e=z-d[i],j=b[s][i];go(i+1,R-z,u+((j&2)?e:0),v+((j&1)?e:0),Math.max(k,Math.abs(e)));
   }
  }
  go(0,H,0,0,0);
  F=F.flatMap(([a,b,c])=>G.map(([u,v,k])=>[a+u,b+v,Math.max(c,k)]));
 }
 return F.filter(([a,b])=>a>=T[0]&&b>=T[1]).reduce((k,[,,j])=>Math.min(k,j),Infinity);
}
let seed=98531;const rnd=m=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>10)%m;
let finite=0,hostile=null;
for(let i=0;i<2400;i++){
 const W=[3,5,7,15][rnd(4)],miss=rnd(W),h=rnd(W);
 const omit=x=>W===15?(mod(x,3)===miss%3||mod(x,5)===miss%5):mod(x,W)===miss;
 const ds=Array.from({length:1+rnd(3)},()=>Array.from({length:1+rnd(3)},()=>1+rnd(4)));
 const b=ds.map(d=>d.map(()=>rnd(4))),T=[rnd(8)-3,rnd(8)-3];
 const a=inverse(ds,b,h,W,omit,T),k=brute(ds,b,h,omit,T);
 if(a!==k)throw Error(JSON.stringify({a,k,ds,b,h,W,miss,T}));if(Number.isFinite(a))finite++;
 if(!hostile&&a===Infinity&&T[0]>0&&T[1]>0&&brute(ds,b,h,omit,[T[0],-100])<Infinity&&brute(ds,b,h,omit,[-100,T[1]])<Infinity)hostile={ds,b,h,W,miss,T};
}
const big=10**12;
if(inverse([[1,big+3]],[[3,0]],0,3,x=>mod(x,3)===2,[big,big])!==big)throw Error("large radius");
console.log({cases:2400,finite,hostile,big});
```
