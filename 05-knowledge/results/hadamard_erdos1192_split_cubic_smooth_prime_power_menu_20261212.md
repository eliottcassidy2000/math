# Smooth split-prime menus lift to all exponents

The [one off-axis finite-field menu](https://github.com/eliottcassidy2000/math/commit/f662913a861415ed7e954012b08953a4b0f52d96) does not automatically give a common lift to higher moduli. Require that each covered target have at least one witness with invertible Jacobian. For every sufficiently large split prime p≡1 mod 3, a single menu of at most (2/log 3)log p+O(1) vertical shifts and **two** off-axis shifts does this. The same menu, lifted once to Z_p, covers at every exponent p^a. Two off-axis shifts are necessary for this smooth-witness requirement even with unlimited vertical shifts.

## The exact extra condition

In Fourier coordinates use the output (s,r,C) with r=(3t−s²)/2 and C=3c. The map is
```
(s,u,v) ↦ (s, uv, (s²+uv)u+s v²).
```
At fixed s the Jacobian determinant of (r,C) against (u,v) is
```
J = 2s v² − (s²+r)u.
```
Passing back to t,c preserves invertibility because 2 and 3 are units. For s r(s²+r)≠0, put B=r(s²+r), w=B/v, and K=sB². Then
```
C=w+K/w²,        J=2K/w²−w.
```
Consequently even the *smooth* vertical image is indexed by K alone. The usual S3 estimate for each nonzero K gives a miss fraction 1/3+O(p^−1/2); deleting up to three branch values changes it by O(1/p). Uniformity follows from the fixed number of tame branch points and fixed degree. There are only p(p−1) tests of this kind, indexed by K and output height. At s≠0,r=−s² the two nonzero square-class images retain all their witnesses; at s=0,r≠0 the nonzero-class image retains all its witnesses. At r=0,s≠0, choosing v=0 gives all nonzero heights smoothly. Zero height has only u=v=0: either v=0 gives s²u=0 or u=0 gives sv²=0. Thus its smooth image is also F_p^×. The earlier first-moment argument with m=ceil(2 log(p)/log(3))+C0 covers all these tests: the square-class penalty is at most 2p((p+1)/(2p))^m, and inverse/zero-height penalties at most p·p^−m.

At s=r=0, J vanishes identically, so vertical shifts never provide a smooth witness there. A single off-axis shift could repair the whole vertical origin line only if its source lower slice had a full smooth image; none of the classified slices does for sufficiently large p. Two shifts do suffice: use (−1,−1/3,0) and (−1,−1/3,1) in the original (s,t,c) frame. Both use the source slice s=1,t=1/3, whose smooth image is F_p^×, and the two translated images have distinct omitted heights.

## Uniform lift

Choose any Z_p lifts of the menu coefficients and the unique lift of the selected primitive cube root via simple-root Hensel. For any target modulo p^a, use its reduction to choose a shift and a smooth witness. Keep this **same shift** for all finer precisions. If an input lifts correctly modulo p^j, its next increment p^jδ contributes J_full δ to the three next output digits; the full Jacobian matrix is invertible modulo p, so there is a unique δ. This inductively supplies the marked input in the same ball at every precision, and also gives full coverage on Z_p³ by that same finite menu. This is a coherent local lift, not a uniform global height bound or an integer-basis result.

```js
for(const p of [7,13,19,31,37,43,61]){
 const m=x=>(x%p+p)%p, smooth=Array.from({length:p*p},()=>new Set);
 const inv3=Array.from({length:p},(_,i)=>i).find(i=>m(3*i)===1);
 for(let s=0;s<p;s++)for(let u=0;u<p;u++)for(let v=0;v<p;v++){
  const r=m(u*v), C=m((s*s+r)*u+s*v*v);
  if(m(2*s*v*v-(s*s+r)*u))smooth[s*p+r].add(C);
 }
 if(smooth[0].size!==0||smooth[p].size!==p-1||smooth[p].has(0))throw Error("repair");
 for(let c=0;c<p;c++)if(!smooth[p].has(m(3*c))&&!smooth[p].has(m(3*(c-1))))throw Error("two shifts");
}
console.log("seven exact smooth-image checks pass");
```

## Two repairs are necessary even without a smoothness requirement

Suppose a fixed finite menu on Z_p uses only one off-axis translation. On the exact lower origin line s=t=0, every vertical shift gives only one height, since uv=0 implies C=0 there. Thus the source lower slice (s0,r0) for the off-axis translation must have *surjective* vertical image: its image is compact, so a nonempty complement is open and cannot be covered by finitely many isolated heights. By reduction and the finite-field classification this forces s0 to be a unit and r0≡0 mod p. In fact r0=0 exactly.

To prove the last assertion, suppose h=v_p(r0)>0 is finite, write i=v_p(u) with 0≤i≤h, and use
```
C=(s0²+r0)u+s0 v²,     uv=r0.
```
The two terms have valuations i and 2(h−i). If 3∤h they never tie, so C=0 is impossible. If h=3j, reaching any C divisible by p^(2j) forces i=2j and v_p(v)=j: outside this tie the smaller valuation is strictly less than 2j. Write u=p^(2j)U, v=p^j V. Reduction of C/p^(2j) now has the ordinary three-sheet form on nonzero U,V with UV=r0/p^(3j) a unit and both coefficients nonzero. Its image is proper for sufficiently large p as above. Hence this source slice is not surjective either.

It remains to rule out the single move with *exactly* r0=0. Keep target s=0, take target r=p^L, and ask for the height equal to the off-axis move's vertical shift (so the requested source C is zero). In the translated source frame s=s0 and r=p^L, because r=(3t−s²)/2 and s is fixed. Such a point would need v³=−(s0²+p^L)p^L/s0, which forces 3|L. Choose L not divisible by 3 and larger than the valuations of all nonzero differences of the requested height from the finite list of vertical shifts. In the vertical frame s=0,r=p^L gives C=p^L u, nonzero and divisible by p^L for any solution. None of the vertical shifts can provide this height, either. This proves that two off-axis moves are necessary for a *fixed finite* menu that covers all depths, even if one allows singular witnesses and context-dependent choices of input. By compactness, a fixed menu that worked modulo every exponent would also cover Z_p³, so the same obstruction applies to the all-exponent formulation.

### Finite-depth price of insisting on only one off-axis shift

For every a≥2 and sufficiently large split p, *even a new menu chosen separately at depth a* needs at least p^floor((a−2)/3) vertical shifts if it uses at most one off-axis shift. This holds with singular witnesses allowed.

On the exact lower origin, each vertical shift gives just one output. If the off-axis source lower slice fails to be onto mod p, this requires at least p^(a−1) vertical shifts. Otherwise that slice must have s0 a unit and r0 divisible by p. If r0 is nonzero modulo p^a, let h=v_p(r0)<a. When 3∤h the valuation min(i,2(h−i)) is always at most floor(2h/3), so every C divisible by p^(floor(2h/3)+1) is missing. When h=3j, the same tie argument above misses an entire output class modulo p^(2j+1). In both cases this leaves at least p^(a−floor(2h/3)−1) targets on the origin line for the vertical menu, more than enough for the stated bound.

Finally suppose r0=0 modulo p^a. Set j=floor((a−2)/3) and move to the target lower slice s=0,r=p^(3j+1), which still has 3j+1<a. In the off-axis frame u and v have valuations i and 3j+1−i. The terms in C have distinct valuations and their minimum is at most 2j. Thus the off-axis move misses **every** height in its translated zero class modulo p^(2j+1). In the vertical frame C=p^(3j+1)u, so each vertical shift can serve only one class modulo p^(3j+1). The missing class contains p^j such classes. Consequently at least p^j vertical shifts are necessary. This is a lower bound only; two off-axis shifts give the logarithmic upper bound above.

### The one-repair price has matching exponent

For fixed sufficiently large split p, the minimum vertical menu size subject to one off-axis move is Θ_p(p^(a/3)). More explicitly an upper bound is O(log p + p^(floor((a−1)/3)+1)) with an absolute implied constant. Keep the same O(log p) smooth vertical menu away from the origin modulo p, and use the single off-axis move (−1,−1/3,0). The following argument fills the remaining origin cylinder with a valuation-indexed vertical menu.

Use C=3c as height. For a given target in the origin cylinder write h=min(v_p(s),v_p(r)); h≥1. The off-axis source coordinates are s'=s+1, r'=r−s, so s' is a unit and h'=v_p(r')≥h. If h≥a, simply choose both lower targets zero in the lifts, and r'=0; this slice is onto. If the source r' is zero, it is also onto. Otherwise any target C with k=v_p(C)<2h'/3 is obtained in the off-axis frame: take u=p^k U, v=r'/u with U a unit. After division by p^k the equation is an invertible linear term in U mod p, because the v² term has higher valuation (2h'−3k>0). The derivative is a unit there, so Hensel supplies the exact height. Thus all potential holes have C divisible by p^ceil(2h/3).

In the original vertical frame, the unshifted slice always contains one whole height class p^h b modulo p^(h+1) for some unit b. If v_p(r)≤v_p(s), put v=r/u and vary unit u. After division by p^h the coefficient of u is a unit and the inverse-square term vanishes mod p. If v_p(s)<v_p(r), put u=r/v and vary unit v instead. After division by p^h the only surviving term is a unit times v²; on every nonzero reduced v it has unit derivative, so at least one full residue ball lifts. This handles zero s or r by the same formulas with the corresponding variable set to zero.

Now for each 1≤h<a include one vertical shift for every height class modulo p^(h+1) that is divisible by p^ceil(2h/3). The difference between a possibly missed target and the good vertical residue class has this divisibility, so one of those shifts works, with all higher digits supplied by the scaled chart. The number of shifts is at most Σ_(1≤h<a) p^(floor(h/3)+1), bounded by a universal constant times p^(floor((a−1)/3)+1). Combined with the preceding lower bound, this gives precisely the exponent 1/3 when the second off-axis move is forbidden. The construction intentionally changes the menu with a; two fixed off-axis shifts avoid that growth entirely.
