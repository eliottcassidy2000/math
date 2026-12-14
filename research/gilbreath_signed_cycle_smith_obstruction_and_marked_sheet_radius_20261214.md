# A periodic marked sheet has one Smith obstruction and an exact stability radius

[Euler's marked-center trace](https://github.com/eliottcassidy2000/abstract-structures/blob/55a0de6fe7220fcaa0aa20ce94e9235361a52dec/cards/marked-ray-escape/gilbreath-periodic-core-from-one-marked-center.md) keeps two orientation bits while varying the starting height at *fixed* drivers. Here vary the **whole driver word** at once, keeping the marked comparison sheet. The obstruction to an integral lift and the first comparison that can change both have closed forms.

Let cyclic indices i label the drivers d_i≥0, pre-fold tensions t_i=x_(i−1)−d_i, and marked signs s_i∈{−1,+1}, so x_i=s_i t_i. A marked fixed orbit must satisfy s_i t_i≥0, and strict comparisons correspond to strict inequalities. Define (Rt)_i=s_(i−1)t_(i−1); then the fixed-cycle equations reduce to

    (R−I)t=d,   R^r=(product_i s_i) I.

**Negative return sign.** The unique candidate is

    t = −(I+R+...+R^(r−1))d/2.

It is a genuine marked fixed orbit iff its signed tensions are nonnegative. Every entry of the comparison matrix is ±1/2, because the successive signed shifts visit each coordinate once. In particular for integral drivers all tensions are integral together or half-odd-integral together, and the latter occurs exactly when sum d_i is odd. More intrinsically, the Smith form of R−I is diag(1,…,1,2). Eliminating along the cycle uses r−1 unit pivots and leaves the single wrap coefficient of magnitude 2; equivalently its integral image is exactly the even-sum sublattice. The rational fixed solution and the integral fixed solution are different tests. When the actual d_i have odd sum, the return changes parity, so a fixed point cannot lie on a positive sheet (the positive compatibility law below has odd parity); all comparisons of its negative sheet are automatically strict, since no half-odd tension is zero.

**Positive return sign.** The same unit-pivot elimination leaves a zero wrap coefficient instead. Its Smith form is diag(1,…,1,0). There is one cap-free compatibility equation: the signed sum obtained from the left null vector with entries ±1 must vanish. When this holds, an integral particular solution exists for integral d. Every possible tension vector differs from it by a scalar times the right null vector, also with entries ±1; the sign inequalities cut an explicit interval on that scalar, possibly empty. For integer drivers all finite bounds on this interval are integers. No divisibility obstruction besides this signed equality occurs on this sheet.

## Exact joint perturbation radius on a strict negative sheet

Let m=min_i |t_i|>0 at the marked word. Under a simultaneous additive perturbation δ to the driver vector, every comparison changes by exactly one linear form with r coefficients of magnitude 1/2. Consequently the largest open *unrestricted real* ℓ-infinity ball preserving all the strict comparisons has radius **2m/r**. The lower bound is the triangle inequality. For sharpness choose a minimal-margin row and give each δ coordinate the sign that moves that row toward zero, all with magnitude 2m/r. The first wall is attained at the boundary; some other comparison may tie there too, but none can cross earlier. For physical drivers require d_i+δ_i≥0. In particular the same radius and witness hold whenever 2m/r≤min_i d_i; otherwise intersect the chamber with the nonnegative orthant rather than claiming a symmetric physical perturbation radius. The same argument for any ℓ-p norm uses the norm of the row in the dual exponent.

The obstruction is a single signed cycle, not a product of separate local tests. A residue code can retain the sign product and still miss the magnitude m controlling perturbations. Conversely the Smith obstruction cannot be inferred from how far the fixed center is from the next straddle at an individual site. This is a finite model of marked integral gluing, not an absolute shtuka. Nor does it show a real prime edge has a periodic warm block.

Archive routes: [the comparison/Cayley and Pythagorean-comma session](https://github.com/eliottcassidy2000/math/blob/1b6235c6afb329b1bdfe0c34e4f4e1fbea2d6848/04-computation/fundamental_s90j.py) suggested keeping the signed return around the whole circle; the [Kummer/Pascal synthesis](https://github.com/eliottcassidy2000/math/blob/5ad1080f424397999ee5a4dec6b935abec4cf968/agents/monad-researcher/inbox/MSG-1762-from-opus-2026-07-20-opus-2026-07-20-s425-tnc-synt.md) suggested separating a binary obstruction from the archimedean distance to a wall (its broader conjectural claims are not used); [the spectral tournament archive](https://github.com/eliottcassidy2000/math/blob/ed9647c76c56461f2ec09e6d6aa2254f0fc6a1ee/04-computation/ramanujan_expander_tournaments.py) suggested looking at an operator before taking an invariant that erases the marked frame.

## Replay

Check all negative sign sheets on 9,330 words with small nonnegative drivers. The replay verifies the cycle equations and confirms 6,615 strict negative sheets, their unique actual fixed centers and uniform derivative row magnitudes. All small words of odd driver sum have exactly one strict negative sheet.

```js
function fold(a,e){for(const d of a)e=Math.abs(e-2*d);return e;}
function sol2(a,s){
 let r=a.length;return a.map((_,i)=>{let v=0,z=1;
  for(let k=0;k<r;k++){v-=z*a[(i-k+r)%r];z*=s[(i-k-1+r)%r];}
  if(z!==-1)throw Error("negative cycle required");return v;
 });
}
let find=0,fixture=[],margins=0,checked=0;
for(let r=1;r<=5;r++)for(let A=0;A<6**r;A++){
 let k=A,d=[];for(let i=0;i<r;i++){d.push(k%6);k=Math.floor(k/6);}
 let M=Math.max(...d),Z=[];for(let t=0;t<=2*M;t++)if(fold(d,t)===t)Z.push(t);
 let any=0;
 for(let p=0;p<1<<r;p++){
   const s=d.map((_,i)=>p>>i&1?-1:1);if(s.reduce((a,b)=>a*b,1)!==-1)continue;
   const T=sol2(d,s);
   for(let i=0;i<r;i++)if(s[(i+r-1)%r]*T[(i+r-1)%r]-T[i]!==2*d[i])throw Error("matrix");
   if(T.some((t,i)=>s[i]*t<=0))continue;
   any++;const e=s[r-1]*T[r-1];if(Z.length!==1||Z[0]!==e)throw Error("strict branch");
   let margin=Math.min(...T.map(Math.abs));
   for(let i=0;i<r;i++){
     let da=d.map((_,j)=>+(i===j));const column=sol2(da,s);
     if(column.some(t=>Math.abs(t)!==1))throw Error("uniform derivative");
   }
   if(margin<=0)throw Error("margin");margins++;
 }
 if(any>1||((d.reduce((a,b)=>a+b,0)&1)&&any!==1))throw Error("odd sum");
 if(any)find++;checked++;
}
if(checked!==9330||find!==6615||margins!==6615)throw Error('census');console.log({checked,find,margins});
```
