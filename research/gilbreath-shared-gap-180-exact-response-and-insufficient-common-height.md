# One varying source gap: exact cap thresholds and the limits of the common read

Work on the actual joint block of 165 prime gaps underlying the first cap-four and cap-six breaks at depth 161 in the [eight-million replay](https://github.com/eliottcassidy2000/math/blob/aa0658523d0cab5ccf483a7c4583e9875e23c787/research/gilbreath-eight-million-prime-cap-handoff-and-first-failure.md). [Hardy's larger-parent trace](https://github.com/eliottcassidy2000/math/blob/7cf6edc130f22916372da286f76cdc5c93357744/research/gilbreath_depth161_first_cap_breaks_share_one_gap_20261215.md) marks the gap 180 and the common depth-153 height 24. This is an exact synthetic response computation on that arithmetic background, not a permitted edit of consecutive primes.

Let x vary over nonnegative even gap sizes, with all other gaps fixed. Write A(x),B(x) for the depth-161 apices at prefix ends 5,418,139 and 5,418,143, and H(x) for their shared position at depth 153. Then:
- A(x)≤4 iff x≤176, equivalently H(x)≤20.
- B(x)≤6 iff x≤170, equivalently H(x)≤14.
- H(x) determines the full ordered pair (A(x),B(x)) on this one-variable family, not only safety. For instance x=172,176,178,180,182 give pairs (2,8),(2,8),(6,12),(6,8),(10,8), and H=16,20,22,24,26. Thus the safe ranges are initial intervals even though the exact responses are not monotone.
- At x≥366 both apices are constant, (102,40), even though H(x)=x−156 keeps growing. A dominant input need not produce an unbounded apex if its internal contributions cancel.

**The limitation is exact.** Hold x=180 fixed but change the outside gap at left rank 5,417,985 from 46 to 42. This is outside the cone of the common H at rank 5,417,986, hence H remains 24, but the pair changes from (6,8) to (10,0), switching the verdict in the second cone. The edit changes the seed by a multiple of four, so the divided parity tape is unchanged; it makes no claim about an actual prime replacement. Thus even the exact shared height and the original hot source do not suffice if the rest of the tape is not fixed. This complements [Parmenides's masked edit](https://github.com/eliottcassidy2000/each-problem/blob/6a3e204b5cfac7d1d91e4880085ee4707dcc8995/gilbreath/depth-161-cap-frontier-shared-gap-and-parity-preserving-edit.md) and [Riemann's signed-comparison test](https://github.com/eliottcassidy2000/math/blob/4b23c38687b07ed4cbbc938228d3ccd7b4544b31/research/gilbreath_sparse_cap_six_materialization_and_first_breaking_cones.md). Mark the limbs when their other inputs can vary.

## The eventual slopes are the binary Pascal stencil

For any single seed coordinate varied positively, the eventual slope at each node is the absolute difference of the two parent slopes. Initially the slopes are 0 and one marked 1, hence they stay binary and are updated by XOR. Here offsets 8 and 4 are not submasks of the order 160, so both final slopes are zero, while the marked inner cell has slope one. This explains why both outputs plateau rather than inferring that from a finite scan. [Shannon independently checked the same plateau and a separate frozen-fragment wheel](https://github.com/eliottcassidy2000/math/blob/3bdb4e26171017b45d65e4bec8f2cb6b1220171f/research/gilbreath_shared_depth161_gap_exact_saturation_and_prime_wheel_20261215.md).

## Exhaustive certificate with an unbounded remainder

The two length-161 cones are the first and last 161 gaps of the joint tape. Evaluate every even x≤366. For the remainder, each cell is affine in x beyond a threshold: subtract the two parents' affine forms and orient by its eventual sign. Track the maximum real root tested over that entire DAG. Above the maximum every sign used by the affine representation is valid by induction. Each final coefficient, intercept and threshold are tested below. The two tails start no later than 366 and 242 respectively. The H-tail then prevents any collision between the unchecked tail and the previously tested part.

```js
const tape=[6,4,12,14,16,14,6,46,180,2,12,10,6,18,12,24,18,2,4,6,36,2,12,16,8,4,42,6,14,46,12,26,16,8,30,12,4,2,30,4,6,2,10,20,10,2,16,8,24,30,18,4,14,4,2,6,22,6,30,20,6,16,18,6,18,6,14,40,6,2,10,72,8,4,60,8,36,10,26,4,20,6,16,2,22,66,2,40,8,28,2,4,38,6,4,12,14,70,12,20,28,2,28,14,10,18,14,34,14,6,34,18,12,6,14,28,24,6,24,8,10,6,2,24,4,2,10,2,30,52,6,8,16,26,18,16,26,28,14,12,10,8,6,10,20,34,56,6,6,54,30,16,62,6,16,8,12,16,8,46,30,18,2,66,24],A0=tape.slice(0,161),B0=tape.slice(4);
function evalCone(g,x,j,side){
 let a=g.slice(); a[j]=x;if(side)a[j-1]=42;
 let h;for(let d=1;d<=161;d++){if(d===153)h=a[j];if(d<161)a=a.slice(1).map((v,k)=>Math.abs(v-a[k]));}
 return [h,a[0]];
}
function tail(g,j){
 let a=g.map((b,k)=>k===j?[1,0]:[0,b]),H=0;
 while(a.length>1)a=a.slice(1).map(([s,t],k)=>{
   s-=a[k][0];t-=a[k][1];if(s)H=Math.max(H,-t/s);
   return s<0||(!s&&t<0)?[-s,-t]:[s,t];
 });return [H,...a[0]];
}
const table=new Map;
for(let x=0;x<=366;x+=2){
 const [h,a]=evalCone(A0,x,8),[h2,b]=evalCone(B0,x,4);
 if(h!==h2 || (a<=4)!==(x<=176) || (b<=6)!==(x<=170) ||
    (a<=4)!==(h<=20) || (b<=6)!==(h<=14) || h>210) throw Error(x);
 const k=String([a,b]);if(table.has(h)&&table.get(h)!==k)throw Error('alias '+x);table.set(h,k);
}
for(const [g,j,target] of [[A0,8,[366,0,102]],[B0,4,[242,0,40]]]){
 if(String(tail(g,j))!==String(target))throw Error('tail');
 if(String(tail(g.slice(j,j+153),0).slice(1))!=='1,-156' ||tail(g.slice(j,j+153),0)[0]>366)throw Error('H tail');
}
if(String(evalCone(A0,180,8,true))!=='24,10'||String(evalCone(B0,180,4,true))!=='24,0')throw Error('collar');
console.log('184 finite checks plus affine tails and the collar edit');
```
