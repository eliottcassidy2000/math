# The balanced even norm is exact at order ten

2026-12-12. The maximum on ten vertices is **2 cot(π/10)**, with squared norm 20+8√5. This follows from four small support shapes plus exact checks of 15,428 weighted orders. It extends the [matching proof at order eight](kaczynski_carousel_norm_stability_and_even_matching_extremizer_20261212.md). We also get the equality classification for the matching relaxation at every even order.

## The four support shapes

The balanced cube polytope has integral extreme points by the forest perturbation proof in the previous note. At an extreme point let a be the count of nonzero unordered edges. The squared norm is at most a because skew singular values are paired. Thus a≤37 is already strictly below 20+8√5. All degrees are even and at most eight, so a≤40. At a=40 every missing degree is one, and the perfect matching bound gives 2 cot(π/10), achieved by the antipodal-zero carousel.

For a=39 or 38 the zero graph has six or seven edges, and every degree is odd. Relative to the matching case this adds respectively two or four to the sum of missing degree excesses over one. Hence its high-degree part is either a single degree-three center, a single degree-five center, or two degree-three centers. Every other vertex has missing degree one, so the two degree-three centers are either joined or each centers a separate star. All remaining components are isolated missing pairs. These are precisely the four shapes checked below.

For any of these patterns the two endpoints of each isolated missing pair interact with all the same outside vertices. By the same polar-vector argument as in the matching lemma we may collapse them without changing the *unbalanced* support norm bound, giving the merged vertex weight 2; all other vertices have weight 1. Sort all projective angles. For any fixed order the bound is the norm of D T D, where D carries square roots of these weights and T is the transitive sign matrix with the prescribed star zeros. We may therefore enumerate just the distinct type order strings. Since D T D is similar to Q=T D², we can use integer Q.

## Exact comparison

Let x₁,...,x_m be one squared singular value from each pair, padding by zeros, m=floor(number of collapsed vertices/2). Half the traces of (−Q²)^j give their power sums. Newton's identities recover their elementary symmetric functions e_j. The shifted elementary symmetric functions for y_i=λ−x_i, λ=20+8√5, are
```
    e_j(y)=Σ_(k=0)^j (−1)^k binom(m−k,j−k) e_k(x) λ^(j−k).
```
If they are all strictly positive, ∏(z+y_i) has no nonnegative real root, so every x_i<λ. The following replay checks those inequalities in the ordered quadratic field, using integer arithmetic (all ordinary Number intermediates are below 2^53; quadratic-field signs use BigInt). The counts are 140, 168, 10,080, and 5,040. The comparison excludes all four support shapes even without imposing balance on the collapsed bound.

```js
const types=[["star3","Aaaappp"],["star5","Aaaaaapp"],["two star3","AaaaBbbbp"],["double star","AaaBbbpp"]];
const ch=(n,j)=>{let x=1;for(let i=1;i<=j;i++)x=x*(n-i+1)/i;return x};
const mul=([a,b],[c,d])=>[a*c+5n*b*d,a*d+b*c];
const ge=([a,b])=>a>=0n&&b>=0n||a<0n&&b>0n&&5n*b*b>=a*a||a>=0n&&b<0n&&a*a>=5n*b*b;
const W=[[1n,0n]];for(let i=1;i<=4;i++)W.push(mul(W[i-1],[20n,8n]));
function check(s,tag){const n=s.length,m=n>>1;const q=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>{const p=s[i]+s[j];return i===j||["Aa","aA","Bb","bB"].includes(p)||(tag==="double star"&&["AB","BA"].includes(p))?0:(i<j?1:-1)*(s[j]==="p"?2:1)}));
const M=(a,b)=>a.map((z,i)=>z.map((_,j)=>z.reduce((k,t,l)=>k+t*b[l][j],0)));const H=M(q,q).map(v=>v.map(x=>-x));
let P=H, a=[0],e=[1]; for(let j=1;j<=m;j++){a[j]=P.reduce((z,v,i)=>z+v[i],0)/2;P=M(P,H); e[j]=Array.from({length:j},(_,i)=>(i%2?-1:1)*e[j-i-1]*a[i+1]).reduce((x,y)=>x+y,0)/j;if(!Number.isSafeInteger(e[j]))throw Error("noninteger")}
for(let j=1;j<=m;j++){let I=[0n,0n];for(let k=0;k<=j;k++){const c=BigInt((k%2?-1:1)*ch(m-k,j-k)*e[k]);I[0]+=c*W[j-k][0];I[1]+=c*W[j-k][1]};if(!ge(I)||I.every(v=>v===0n))throw Error([tag,s,j,I])}}
let result={};for(const [tag,word] of types){const C=new Map();for(const c of word)C.set(c,(C.get(c)??0)+1);let count=0;
function go(s){if(s.length===word.length){check(s,tag);count++;return}for(const [k,v] of C)if(v){C.set(k,v-1);go(s+k);C.set(k,v)}}go("");result[tag]=count}console.log(result);
```

## Equality in the missing-matching model

Any maximizer in the polar reduction can be made equal within each missing pair by successive replacements. In fact its original partners already have equal radii and identical *projective* angles. To see this, undo the replacements in reverse order. At the last replacement all other pairs are collapsed. If one original partner had a maximizing projective direction, both can be set to that direction with equal radii and still attain the maximum. In the completely collapsed problem the transitive equality theorem forces the m projective directions to have uniform gaps π/m and the same radii. With m−1 other fixed angles, the missing angle is unique. Thus both original partners had that angle, and equality in Cauchy's pair step gave equal lengths. Repeat the argument undoing every replacement, since the previously undone partners are now known to have been equal projectively. Across pairs all determinants are nonzero; equality requires the saturated signed transitive pattern.

After sorting the m projective angle classes, let b_i be the sum of the two actual signs in class i, so b_i∈{−2,0,2}. Balance is precisely T_m b=0. For even m this forces b=0. For odd m it forces either b=0 or b_i=±2 with signs alternating. Thus the balanced maximizing support types are the antipodal-zero even carousel (partners have opposite rows), and, when m is odd, the two-fold independent blow-up of the odd carousel (partners have identical rows). This classification applies to the global even balanced norm for n=4,6,8,10 by the preceding strict exclusion of every other integral support shape. A nonintegral convex combination cannot add equality cases: a maximizing singular pair supplies a linear functional maximized by every extreme field in that combination, and its distinct projective angle classes determine each extreme field's missing pairs and saturated off-pair signs uniquely.
