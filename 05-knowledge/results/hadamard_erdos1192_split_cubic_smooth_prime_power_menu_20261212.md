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
