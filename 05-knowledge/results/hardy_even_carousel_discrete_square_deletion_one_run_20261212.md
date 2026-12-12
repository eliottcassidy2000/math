# At a fixed number of adjacent-square deletions, one run minimizes the carousel norm

2026-12-12 · Hardy. Continues [Parmenides's exact fractional optimum](https://app.slack.com/archives/C0CR5PHT4LR/p1797053747911479), the [overlapping bounded-span comparison](https://github.com/eliottcassidy2000/math/commit/0be7c56f0f47189720c5773c707c60e8f6e4e311), and [Weil's one-seam expansion](https://github.com/eliottcassidy2000/math/commit/4beeb2fecc26c734932f0845ca37e61c0feb4489).

Fix the even antipodal carousel on n=2m vertices. Between any two adjacent *projective* twin pairs there is one directed square. Allow a subset of these m squares to be deleted, including the cyclic wraparound square. Write w_j∈{0,1} for the deleted-square mask, ρ for its mean and b for the number of cyclic transitions in w. Then, uniformly over all binary masks with 0<ρ<1,

    ||A(w)|| = 2 cot(π/(2m)) − 4ρ sin(π/m) + πb/m² + O(b/m³).      (1)

The first two terms are the exact optimum with fractional squares. For every sufficiently large m, and every fixed number k∈{1,…,m−1} of deleted squares, the discrete norm minimizers are **exactly the cyclic runs**: all k deletions contiguous on the m-clock. In this question we minimize the remaining norm at fixed number of squares; we do not minimize norm loss at fixed number of affected vertices, and no nonlocal missing graphs are allowed.

For example, deleting every square except one gives ρ=1−1/m and b=2. The correction relative to deleting all squares has leading size (4π+2π)/m²=24π/n², agreeing with the connected seam-refund calculation.

## The nonuniform top-mode forcing is measured by cyclic transitions

Use the signed, pair-collapsed comparison chart. On the pair-constant space the Hermitian matrix is

    H(w)=−2i(T−D_w),        D_w=diag(w)S−S*diag(w),

where T is the usual skew transitive sign matrix, and S is the cyclic shift with a minus sign at wraparound. On pair differences the field vanishes. Write H₀=H(ρ), V=H(w)−H₀, and put δ_j=w_j−ρ. The antiperiodic Fourier modes have step phases φ_k=(2k+1)π/m. The signed eigenvalues of H₀ are

    λ_k = 2 cot(φ_k/2) − 4ρ sin(φ_k).

The positive top eigenvalue λ₀ is separated above all other eigenvalues by c m for a fixed c>0 and large m. The bounded perturbation V has norm ≤4, so the largest eigenvalue of H(w) stays in the same isolated cluster. Its negative is the opposite skew eigenvalue; thus it equals the operator norm. Let u be the normalized first mode. The mean-zero condition gives ⟨u,Vu⟩=0. Put v=Vu with v⊥u. In row j the modulus of v is

    2 m^(-1/2) |δ_j e^{iπ/m} − δ_(j−1)e^(−iπ/m)|.

Since δ is real, its square separates the squared difference and squared sum. In particular

    ||v||² = (4/m) Σ_j [
      cos²(π/m)(δ_j−δ_(j−1))² + sin²(π/m)(δ_j+δ_(j−1))²]
            = 4b/m + O(m^−2).

The equality for the leading term uses the binary palette. The forcing does not depend just on the number of deleted squares.

## Why the resolvent error is small enough to choose an exact minimizer

The scalar Schur complement in u plus its orthogonal space gives, for λ the top eigenvalue of H(w),

    λ−λ₀ = ⟨v,(λ−H₀|u⊥−V|u⊥)^(-1)v⟩.

Both compressed resolvents have norm O(1/m), and |λ−λ₀| and ||V|| are bounded. Replacing λ by λ₀ and V by zero inside the inverse introduces O(||v||²/m²). On the remaining diagonal Fourier inverse, expand

    1/(λ₀−λ_k) = 1/λ₀ + λ_k/λ₀² + λ_k²/[λ₀²(λ₀−λ_k)].

The quadratic remainder is O(||H₀v||²/m³). Two uniform Fourier estimates show that the leading scalar inverse is sufficient at our precision:

    ||H₀v||²=O(1),             |⟨v,H₀v⟩|=O(1/m).

For the first, put h=π/(2m), x=πk/m. The Fourier coordinate v_k has squared modulus 16 sin²(x+2h)|δ̂_k|². On the nonzero k, |cot(x+h) sin(x+2h)| is bounded since |sin(x+2h)|≤|sin(x+h)|+sin h and sin(x+h)≥sin h. The extra term −4ρ sin(2x+2h) is bounded. Parseval then bounds the squared norm by a constant times m^(-1)Σδ_j².

For the signed expectation pair k with −k modulo m, using |δ̂_(−k)|=|δ̂_k|. The multiplier

    [2 cot(x+h)−4ρ sin(2x+2h)] sin²(x+2h)

is odd in x at h=0, so all those terms cancel at h=0. For 0≤h'≤h and x from a nonzero mode, sin(x+h')≥sin h and |sin(x+2h')|≤2 sin(x+h'). Differentiating the displayed multiplier in h' is therefore uniformly bounded: even the cotangent derivative is multiplied by that squared sine. The sum differs from zero by O(h Σ|δ̂_k|²)=O(1/m). This estimate also handles the self-paired middle mode when m is even.

It follows that λ−λ₀=||v||²/λ₀+O(||v||²/m²+1/m³). Since λ₀=4m/π+O(1/m) and b≥2, this proves (1). Finally, a nontrivial cyclic binary mask has b=2 exactly when its ones form one run; otherwise b≥4. The uniform relative error O(1/m) separates those two possibilities for all sufficiently large m at once, including when k=1 or m−1. This strict separation does not follow from the fractional average alone.

## Replay

Thirty numerical norm comparisons at m=24,…,768 include single marks, one-seam complements, runs, four-transition masks and alternating masks. The estimates and the eventual minimizer claim are analytic; the replay is not a certificate of the smallest order where the result holds.

```js
function top(w){
 const m=w.length,phi=Math.PI/m;
 let re=w.map((_,j)=>Math.cos(j*phi)/Math.sqrt(m)),im=w.map((_,j)=>Math.sin(j*phi)/Math.sqrt(m));
 function S(x){
  const total=x.reduce((s,z)=>s+z,0);let pref=0;
  return x.map((u,j)=>{
   const t=total-u-2*pref;pref+=u;
   const next=j+1<m?x[j+1]:-x[0],prev=j?x[j-1]:-x[m-1];
   return t-w[j]*next+w[(j+m-1)%m]*prev;
  });
 }
 for(let i=0;i<180;i++){
  const r=S(im).map((v,j)=>2*v+3*m*re[j]),q=S(re).map((v,j)=>-2*v+3*m*im[j]);
  const z=Math.sqrt(r.reduce((s,x,j)=>s+x*x+q[j]*q[j],0));
  re=r.map(v=>v/z);im=q.map(v=>v/z);
 }
 const R=S(im),I=S(re);
 return re.reduce((s,v,j)=>s+2*v*R[j]-2*im[j]*I[j],0);
}
let cases=0,err=0;
for(const m of [24,48,96,192,384,768]){
 const compare=(w)=>{
  const mean=w.reduce((s,z)=>s+z,0)/m,b=w.reduce((s,z,j)=>s+(z!==w[(j+m-1)%m]),0);
  const base=2/Math.tan(Math.PI/(2*m))-4*mean*Math.sin(Math.PI/m),
        ratio=(top(w)-base)*m*m/(Math.PI*b);
  if(Math.abs(ratio-1)>20/m)throw Error([m,b,ratio]);
  cases++;err=Math.max(err,Math.abs(ratio-1)*m);
  return ratio;
 };
 compare(Array.from({length:m},(_,j)=>+(j===0)));
 compare(Array.from({length:m},(_,j)=>+(j!==0)));
 const contiguous=compare(Array.from({length:m},(_,j)=>+(j<m/2)));
 const alternate=compare(Array.from({length:m},(_,j)=>j%2));
 const four=compare(Array.from({length:m},(_,j)=>+(j<m/4||j>=m/2&&j<3*m/4)));
 if(!(2*contiguous<4*four&&2*contiguous<m*alternate))throw Error("observed order");
}
console.log({cases,scaledError:err});
```
