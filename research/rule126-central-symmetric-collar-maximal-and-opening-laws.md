# Exact range of Rule 126 symmetric seam cancellation

[Euler's seam reflection](https://github.com/eliottcassidy2000/math/blob/acc1112793c2ca5b2d586bd16d7b2700a86f25bc/research/euler-rule126-central-seam-exact-reflection.md) gives equality of the two column measures on centered intervals of radius at most 1/8. That collar is maximal, and there are no other nontrivial equal-radius coincidences. For the crossing and panel laws μ,λ define

    H(r) = μ([1/2−r,1/2+r]) − λ([1/2−r,1/2+r]).

Then H(r)=0 on [0,1/8] and at r=1/2, and **H(r)>0 for every 1/8<r<1/2**. The two boundary openings have exact small-scale laws:

    H(1/8+ε/2) = H(1/8+ε)/ρ      (0<ε≤1/32),
    H(1/2−ε/2) = H(1/2−ε)/ρ      (0<ε≤1/8),

where ρ=(3+√17)/2. At ε=2^(−k) the values are exactly 2ρ^(−k) at the inner opening (k≥5) and 2ρ^(−k−1) at the outer closing (k≥3). Near both boundaries the magnitude is comparable to ε^(log₂ρ), without the logarithmic factor in the individual central seam masses.

## Reduce all radii to one signed prefix

Put Δ=μ−λ and let R reflect about 1/2. The symmetric sum measure Σ=Δ+R_*Δ is represented by X=(C−P)+Π(C−P), where Π is the [carry involution](https://github.com/eliottcassidy2000/math/blob/1ea47c7229f93a97f0a79542c04dcfa014e97491/research/rule126-column-marginals-sharp-factor-three-and-central-seam.md) and its Perron row is invariant. For x=1/2−r,

    H(r)=Σ([x,1/2])=−Σ([0,x]),

since Σ is symmetric of total zero and nonatomic. Physical prefix 011 has zero Σ terminal.

For a physical prefix s let v be the terminal vector for all earlier same-depth bins, and w the terminal of the named bin. For a cut inside the bin, the signed prefix mass is at most the Perron evaluation of v+max(w,0) times ρ^(−|s|): restricting to any suffix event can collect no more than the entire positive terminal mass. This exact test is strictly negative on 00010, 00011, 0010 and 0011, which cover [1/16,1/4].

On bin 010, from 1/4 to 3/8, the terminal w is nonnegative and is positive on anchor states 1 and 5. Every suffix word from anchor 1 has a path to an anchor, so every suffix cylinder has strictly positive Σ-mass. The full prefix through the end of 010 has mass zero. Every earlier cut inside that bin therefore has negative signed prefix. Finally the bin 000 has a terminal fixed by digit 0. For x≤1/16 its prefix at x is 1/ρ times the prefix at 2x; repeating puts the cut in [1/16,1/8]. This proves strict negativity for every 0<x<3/8.

## Endpoint laws

The fixed terminal on bin 000 gives the outer closing law. Bin 01011 ends at 3/8 and its terminal is fixed by digit 1, so refinement toward its right edge also scales mass by 1/ρ. The latter normalized Perron evaluation is 2; the negative of the former is (√17−3)/2=2/ρ. This yields both dyadic formulas. For other radii, use positivity throughout 010 at the inner boundary, and exact scaling of the continuous strictly positive function −Σ([0,x]) on [1/16,1/8] at the outer boundary. No monotonicity of the outer amplitude is assumed.

## Tiny exact replay

Use the [Perron setup](https://github.com/eliottcassidy2000/math/blob/8db407e0181bb320db801e5160e7ad45837aa19a/research/rule126-bottleneck-column-transport-certified-limit.md) up to but excluding `let U=[cross]`. Append:

~~~js
{
const pp=[0,5,6,7,8,1,2,3,4,15,16,13,14,11,12,9,10];
const X=cross.map((c,i)=>c-panel[i]+cross[pp[i]]-panel[pp[i]]);
if(X.map(String).join()!=="0,0,0,1,-1,0,0,1,-1,1,0,0,0,0,0,1,0")throw Error("reflection terminal");
const add=(u,v)=>u.map((x,i)=>x+v[i]),TT=w=>E.map(r=>r.reduce((z,[b,j])=>z+w[j],0n));
function f(s){let v=X.map(()=>0n),w=X;for(const d of s){const b=+d;v=b?add(TT(v),T(w,0)):TT(v);w=T(w,b);}return [v,w];}
for(const s of ["00010","00011","0010","0011"]){
 const [v,w]=f(s),z=add(v,w.map(t=>t>0n?t:0n));
 if(sign(sum(z))>=0)throw Error("uncertified signed prefix");
}
const [v,w]=f("010");
if(w.some(x=>x<0n)||w[1]<=0n||w[5]<=0n||sign(sum(add(v,w)))!==0)throw Error("positive tail");
if(f("011")[1].some(Boolean))throw Error("central cancellation");
const l=f("000")[1],r=f("01011")[1];
if(String(l)!==String(T(l,0))||String(r)!==String(T(r,1)))throw Error("scale law");
if(div(dot(l),dot(cross)).map(String).join()!=="3,-1,2" ||
   div(dot(r),dot(cross)).map(String).join()!=="2,0,1")throw Error("scale coefficient");
}

~~~

This is about the public Rule 126 marginal measures, not a Rule 30 prize.
