# Exact signed margins on crossing wheel spans: proximity by gap compression

This complements [Euclid's threshold lift](https://github.com/eliottcassidy2000/math/blob/12ad8b521aa335e99dcf877d963a5486ee43fa7a/research/gilbreath_unknown_wheel_phases_threshold_lift_overlapping_spans_20261214.md), which finds an optimum for arbitrary crossings but does not imply attainment of an *interior* value, and [Riemann's tree quotient](https://github.com/eliottcassidy2000/math/blob/ba3ab70b94ac68f72f8e8f351f9bf8fa2cf0087c/research/gilbreath_crossing_wheel_spans_tree_quotient_symbolic_inverse_20261214.md), which factors edge choices when there is no cycle. Here cyclic quotients are allowed. The exact-value decoder is polynomial for bounded treewidth at a fixed radius, and the same proximity statement holds without a treewidth assumption.

## Model and theorem

Contract the exact span equations as in Riemann's note. This gives v potentials, an exact root 0, constraints x_j-x_i <= C_ij, prescribed allowed residues modulo W at vertices, and an integer signed objective c·x (plus a removable constant). Assume sum c_i=0, as for any objective of differences. Write B for the positive mass of c. Separate one common wheel omission class throughout. The difference system at a fixed radius is bounded after rooting, since driver deviations are bounded and the quotient is connected.

**Proximity for one exact quota.** Fix any real solution x of the unrounded difference system and the desired equality c·x=T. If an integral solution y exists on a given compatible wheel word with the same equality, one exists on **that same word** within coordinate distance
`D'=(v-1)W+W(v+1)B`
of x. If x is integral, replace (v-1)W by (v-1)(W-1). Neither the size of T nor the gaps or span lengths occur in D. For B=0 the second term is zero.

Proof. Order the deviations d_i=y_i-x_i and let g_j be their successive nonnegative gaps in that order. Any independent shrinking of those gaps preserves all difference inequalities: each new difference of deviations is between zero and its original value, so the new actual difference is between the corresponding differences for x and y. Recenter at the anchored vertex, keeping its deviation zero. Shrinking each g_j by an integer multiple of W preserves every original residue and integrality of y.

Write g_j=r_j+W n_j with 0<=r_j<W and nonnegative integer n_j. Let b_j be the sum of c_i above the j-th gap. Then |b_j|<=B and c·d=Σ b_j g_j=0. Therefore the integer K=Σ b_j n_j satisfies |K|<=(v-1)B. Take a componentwise subvector n'<=n of minimum total size such that Σ b_j n'_j=K. Represent it by a list of signed integers in [-B,B] summing to K. No nonempty sublist can sum to zero, since it could be deleted. When K>=0, order the list by taking a positive entry when the running sum is <=0 and a negative entry otherwise, while both signs remain. This keeps the running sum in [-B,B]. After one sign is exhausted the tail moves monotonically to K. Thus all running sums, including the initial zero, lie in [-B,max(B,K)] and are distinct. The list has length at most 2B+|K|. For K<0 negate all entries. For B=0 use the empty list. Shrink each gap to r_j+W n'_j. Their sum is at most D', with the tighter stated rounding term when x is integral. The equality is preserved by the retained weighted sum and all coordinates are within D' of the rooted x.

**Threshold variant.** If x is an integral optimum of the unmarked linear objective and y an optimum on any feasible wheel word, a gap of size at least W can be shrunk by W without changing the objective. Indeed moving x toward y by W on the upper-set cut is feasible, and moving y toward x by W on that cut is feasible and congruence-preserving. Recenter each move at the root. Their objective changes are opposite, so both are zero by optimality. This gives the sharp proximity radius (v-1)(W-1). Sharpness: require increasing potentials along a path, anchor zero, and prescribe differences congruent to W-1 from vertex to vertex, with x=0 and constant objective. Each actual difference is at least W-1. This variant has a 420-box exact replay below.

## Algorithm for an interior exact target

Check the real difference system with the exact quota by linear programming. Use one feasible real x if it exists. Each vertex can now be restricted to *actual integers* in [x_i-D',x_i+D'] satisfying the local wheel class. On a supplied width-t decomposition of the quotient, use a bag DP over these short domains and the remaining exact objective sum. Score the correction relative to the coordinatewise floor of x (an integer vector); charge each vertex's correction exactly once. Every correction has magnitude at most D'+1, so the partial sums have magnitude at most 2B(D'+1). The sum coordinate therefore has polynomial range, and the bag tables have polynomial size for fixed t. Check each difference bound in a bag containing its endpoints; join by matching assignments and convolving the attainable partial sums. This searches internal phase words without assuming convexity or losing a genuine hole. The domain size and correction budget do not depend on physical magnitudes. It does not impose several exact objective equalities or certify consecutive prime realization.

## Symbolic inverse: freeze the relaxed center once

The proximity theorem of [Neményi](https://github.com/eliottcassidy2000/math/blob/edc85abb05417cdfddf3c047912bfd3595a4131f/research/gilbreath_unknown_wheel_phases_common_proximity_chart_crossing_spans_20261214.md), or the slightly tighter elementary cancellation count above, gives an inverse without constructing any parametric tree-decomposition chart.

Solve **one real LP** for the least physical radius k0>=0 with the exact objective equality and all span and positivity constraints, ignoring the wheel. If infeasible, no numerical radius can work. Otherwise freeze an LP optimizer x0. It is an equality solution at *every* k>=k0, because only the radius inequalities relax. Thus at every candidate radius a feasible wheel witness can be found in the *same* fixed chart about x0.

If any wheel witness exists, there is one by radius ceil(k0+2D'). To see this, let y be a witness at some radius and replace it by a nearby witness at that same radius, using the theorem if the radius is >= k0. Every positivity bound and span lock survives. Each physical driver is a **difference of two potentials plus a fixed offset**; its absolute edit is therefore at most k0+2D'. This is enough at the cutoff regardless of its original radius. The lower bound is ceil(k0); preservation of the exact quota makes fixed-radius feasibility monotone. Run the bounded-width decoder at the upper cutoff for existence and, if feasible, binary search only this short interval. Runtime uses O(log(2+D')) calls to the same fixed chart, irrespective of the digit length of the optimum radius or the target. The explicit radius-window theorem holds at every graph width; the polynomial decoder is for fixed width. It is an exact center-and-bound transfer, not a prime-realization claim.

Archive lenses: [Erdős–Straus split/inert experiments](https://github.com/eliottcassidy2000/math/commit/38853da6ebc723146174b8b8e33ae59b893c0653) for keeping the residue class fixed, [Dudeney/Fermat composition guards](https://github.com/eliottcassidy2000/math/commit/25ccfaa9caba673990c79c877b877394552b24ae) as a historic prompt for cutting only at jointly compatible boundaries, and [the finite wide-Rayleigh comparison](https://github.com/eliottcassidy2000/math/commit/6ae00e978f2ce4deabaa27ed5ed0a816e1c1b14a) for distinguishing a scalar optimum from an exact interior value.

## Replay: threshold proximity

```js
const mod=(x,m)=>(x%m+m)%m;
let seed=73319;
const rnd=m=>(((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>4)%m);
let checked=0,feasible=0,near=0;
for(let t=0;t<420;t++){
 const v=3+rnd(3),W=2+rnd(4),M=3+rnd(3),E=[];
 for(let i=0;i<v;i++)for(let j=0;j<v;j++)if(i!==j&&rnd(3)===0)E.push([i,j,rnd(2*M+1)-M]);
 const c=Array.from({length:v},()=>rnd(5)-2);c[0]-=c.reduce((a,b)=>a+b,0);
 const dom=Array.from({length:v},()=>Array.from({length:W},()=>rnd(3)!==0));dom[0][0]=true;
 let opt=-Infinity,x0,yopt=-Infinity,all=[];
 function f(a){
  const i=a.length;
  if(i<v){for(let j=-M;j<=M;j++)f([...a,j]);return;}
  if(E.some(([i,j,w])=>a[j]-a[i]>w))return;
  const val=a.reduce((s,x,i)=>s+x*c[i],0);
  if(val>opt){opt=val;x0=a;}
  if(!a.every((x,i)=>dom[i][mod(x,W)]))return;
  if(val>yopt){yopt=val;all=[];}
  if(val===yopt)all.push(a);
 }
 f([0]);checked++;
 if(!all.length)continue;feasible++;
 if(!all.some(a=>a.every((x,i)=>Math.abs(x-x0[i])<=(v-1)*(W-1))))throw Error(JSON.stringify({v,W,E,c,x0,all}));
 near++;
}
console.log({checked,feasible,near});
```
