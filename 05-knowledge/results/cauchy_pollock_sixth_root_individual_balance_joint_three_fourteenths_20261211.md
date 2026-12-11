# Pollock’s escaped positions have a sharp one-sixth scale and a larger joint barrier

**Proved for the fixed four-position bank, without assuming a particular Pell sequence.** The individual remaining positions +2 and +4 each attain radius √m/2+(40^(−1/3)+o(1))m^(1/6), and this correction is optimal. With five distinct indices the sharp individual coefficient is 20^(−1/3) instead. By contrast, fitting **both** positions at the same center requires a shared radius at least √m/2+(4800^(−1/7)−o(1))m^(3/14). These are balance results, not a proof of pointwise Pollock or an exclusion of wider common representations.

As in the [five-target bank](cauchy_pollock_five_consecutive_two_moment_fibers_20261211.md), use T(x)=(x³−x)/6, Q₀=32264, Nₘ=5T(m)+16132m. The fixed offset tuples at positions j=−1,0,1,3 have radius at most 127, independent of m. We study the two remaining positions j=2,4. For five offset moments S,Q,C,

    (3m²−1)S+3mQ+C=3mQ₀+6j.

## 1. Lock the median, then pair the translated extremes

Put r₀=√m/2. Work temporarily with any witnesses in a radius R=r₀+O(m^β), where 1/6≤β<1/4. From Q≤5R² and |C|≤RQ the sum must be S=0 or −1. The S=0 equation forces Q=Q₀ for large m, by bounding Q on either side with 3m±R; the [3,072-list fixed-moment census](cauchy_pollock_five_consecutive_two_moment_fibers_20261211.md) has neither C=12 nor C=24. Thus S=−1. Let k=Q−m−Q₀, so C=6j−1−3mk and |k|=O(√m) at first.

There must be at least two offsets of each strict sign: otherwise Q≤R²+(R+1)², below Q=m+O(√m). Let s be the median. The [box-slice inequality](cauchy_pollock_first_local_phase_integer_balance_exclusion_20261211.md) gives

    |s| ≤ 3(4R²+2R+1−Q)/(2(R+2)) = O(m^β).

The four extreme deficits R−|vᵢ| sum to at most (4R²−Q+s²)/R=O(m^β). Write the extrema as ±r₀+wᵢ, two of each sign. Then wᵢ=O(m^β) and Σwᵢ=−1−s. Cubing yields

    C = −3m(1+s)/4 + O(m^(1/2+2β)+m^(3β)).

Comparison with the exact C gives s=4k−1+o(1). Both sides are integers, so **s=4k−1 exactly** for all sufficiently large m in this range. In particular k=O(m^β). Translate every offset by k. The translated singleton is 5k−1 and the four extremes sum to zero, so they have the form

    (a+u,a−u,−a+v,−a−v),        a>0, u,v≥0.

The values a,u,v are integers or half-integers, with u,v each of the same integral/half-integral type as a. Define Δ=u²−v² and ρ=u²+v². The exact translation identities, including the cube identity in the [shifted square-sum paper](cauchy_pollock_first_shifted_square_sum_lane_modular_gate_20261211.md), now give

    (2a)Δ = P_j(k) := 2j+(Q₀−5)k+25k²−40k³,
    m = (2a)²+20k²−9k+1−Q₀+2ρ.                          (1)

This is a **moving square-sum quotient**, not the old fixed k=0 or k=−6 shelf. The actual radius is at least a+|k| since the two translated centers become a−k and −a−k on moving back. In the allowed regime, u,v=O(m^β), so (1) implies a=r₀+O(m^(2β−1/2))=r₀+o(1).

Neither P₂ nor P₄ has an integer zero (an integer root must divide 4 or 8 respectively; the replay checks these divisors). Thus Δ is a nonzero integer. Moreover u+v and |u−v| are positive integers with product |Δ|. Consequently

    2ρ ≤ Δ²+1.                                           (2)

This last inequality uses the integer radial factors. It is not a continuous box bound.

## 2. Sharp individual scale, including distinctness

Equation (1) with 2a∼√m implies |P_j(k)|≥(1−o(1))√m. Therefore |k|≥(40^(−1/3)−o(1))m^(1/6). If all five indices must be distinct, |Δ|=1 is impossible: half-integer radii give an even difference of squares, and integer radii with difference 1 require one radius to vanish. So |Δ|≥2, giving |k|≥(20^(−1/3)−o(1))m^(1/6). These lower bounds hold for every sufficiently large center in the asymptotic sense: a sequence with a bounded candidate coefficient falls inside the regime just analyzed.

They are attained separately by explicit integer clocks. For either j and large integral |k|, P_j(k) is even. Take 2a=|P_j(k)|, and take (u,v)=(1,0) or (0,1) according to its sign. Define m by (1) and subtract k from each translated offset. Then all moments and the target hold exactly, with positive indices since m grows like k⁶. The radius is a+|k|+O(1), giving the claimed coefficient. For distinctness take k≡2 or 3 mod4, for which P_j(k)≡2 mod4. Use 2a=|P_j(k)|/2 (odd), and radii (3/2,1/2) in the correct order. This gives Δ=±2, five distinct positive indices for large |k|, and the stated sharp distinct coefficient.

For example k=100 on the +2 clock gives m=1334009588784055; on the +4 clock it instead gives m=1334009296591303. The corresponding centers are not being treated as interchangeable.

## 3. A common center forces the larger three-fourteenths scale

Suppose both positions have witnesses in a shared radius r₀+O(m^(3/14)). Apply (1) to their marked data, writing the shifts k,l and the positive doubled centers W₁,W₂. Their squares differ by O(m^(3/7))=o(√m). Since W₁,W₂ are integers and both asymptotic to √m, **W₁=W₂=W** for large m. The resulting identities are

    (k−l)(20(k+l)−9)=2(ρ₄−ρ₂),   W divides P₂(k) and P₄(l).        (3)

If k=l, the second relation would give W|4, absurd. Write K=max(|k|,|l|); K→∞ by the individual bound. From (1)–(2), the absolute right side of the first identity is at most

    max(Δ₂²,Δ₄²)+1 ≤ (1600+o(1))K⁶/m +1 = o(K²).

Thus |k| and |l| are both (1+o(1))K. When they have the same sign set e=l−k; otherwise set e=l+k. The first identity in (3), in the respective cases, gives

    |e| ≤ (40+o(1))K⁵/m + O(1),       e=o(K).

In the same-sign case W divides P₂(k)−P₄(l). This integer is nonzero for large K: if k=l it is −4; otherwise the cubic with the shared nonconstant coefficients has derivative of magnitude (120+o(1))K² on the interval between k,l. In the opposite-sign case W divides their sum, which is also nonzero. In fact, writing B=Q₀−5, it equals

    12+Be+25e²−40e³+(120e−50)kl.

The last term dominates: |kl|∼K², |120e−50| is bounded below by a positive constant times 1+|e| for integral e, and e=o(K). In both cases the nonzero multiple of W has absolute value at most

    (120+o(1))K² |e| + O(K²)
    ≤ (4800+o(1))K⁷/m + O(K²).

Since 2β=3/7<1/2, the last error is o(W). Therefore K≥(4800^(−1/7)−o(1))m^(3/14), and the shared radius is at least r₀+K−o(1). Equivalently any sequence of joint witnesses must have normalized radius excess with liminf at least this constant: if the normalized ratio is unbounded there is nothing to check, and any bounded subsequence is covered by the proof.

The joint exponent is a proved **lower bound**, not known attained. In particular two separately optimal sixth-root clocks cannot be synchronized by insisting their local residues or their leading heights match. The old full-local shifted shelf and the new polynomial clocks are complementary, not a six-consecutive construction.

## From the archives

- [March S90v Paley square-root staircase](https://github.com/eliottcassidy2000/math/commit/f6a518035815818dc06236c7f3583731923054c4) prompted separating an actual discrete square increment from a continuous norm scale. Here W is literally integer and widely spaced in W²; no path-count or spectral equality is assumed.
- [October S41 golden-direction axis test](https://github.com/eliottcassidy2000/math/commit/7af0b145fe267380395fbd53860516ee8814ae91) distinguished two axis fibers whose mixed connection was unavailable. Here W can be identified on both arithmetic fibers exactly, but the remaining divisions force a new joint obstruction.
- [November S16 first-creator endpoint genealogy](https://github.com/eliottcassidy2000/math/commit/9d7c9f47352e2b4ad06e45658531eac8327046d5) prompted isolating the marked exceptional coordinate before passing to an unmarked count. In this proof the median survives as s=4k−1; there is no inference from the A000568 count or a Hamilton path recurrence.

Next constructive problem: produce a common center in (1) with *two different factorizations* of Δ and the exact congruence (3), instead of aligning separate marginal clocks. Do not read that objective as a solution of the original five-term Pollock conjecture.

## Integer replay of the explicit clocks

```js
function replay(){

const T=x=>(x*x*x-x)/6n, q0=32264n, abs=x=>x<0n?-x:x;
const p=(j,k)=>2n*j+(q0-5n)*k+25n*k*k-40n*k*k*k;
const S=(v,a)=>v.reduce((r,x)=>r+x**BigInt(a),0n);
function check(x,msg){if(!x)throw Error(msg);}
for(const j of [2n,4n])for(let k=-8n;k<=8n;k++)if(k!==0n&&(2n*j)%k===0n)
 check(p(j,k)!==0n,"integer root");
function build(j,k,d){
 const P=p(j,k);check(P!==0n&&P%d===0n,"divisibility");
 const W=abs(P/d), [L,H]=d===1n?[0n,2n]:[1n,3n], [U,V]=P>0n?[H,L]:[L,H];
 check((W+U)%2n===0n&&(W+V)%2n===0n,"half-integer match");
 const y=[(W+U)/2n,(W-U)/2n,(-W+V)/2n,(-W-V)/2n,5n*k-1n],v=y.map(x=>x-k);
 const m=S(y,2)-q0+k-5n*k*k;
 const N=5n*T(m)+q0*m/2n;
 check(m>0n&&v.every(x=>m+x>0n),"positive");
 check(S(v,1)===-1n&&S(v,2)===m+q0+k&&S(v,3)===6n*j-1n-3n*m*k,"moments");
 check(v.reduce((r,x)=>r+T(m+x),0n)===N+j,"target");
 check(new Set(v).size===(d===1n?4:5),"distinctness");
 return [String(m),String(N),v.map(String)];
}
let count=0;
for(const j of [2n,4n])for(let k=-320n;k<=320n;k++){
 if(abs(k)<40n)continue;
 build(j,k,1n);count++;
 if((k%4n+4n)%4n>=2n){build(j,k,2n);count++;}
}
return {count,plus2:build(2n,100n,1n),plus4:build(4n,100n,1n),
        distinct4:build(4n,102n,2n)};

}
console.log(replay());
```
