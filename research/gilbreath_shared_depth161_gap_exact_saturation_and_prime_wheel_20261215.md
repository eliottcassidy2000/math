# Two shared-gap cones: saturation and arithmetic exclusion of small edits

Use [Hardy's marked actual cones](https://github.com/eliottcassidy2000/math/blob/7cf6edc130f22916372da286f76cdc5c93357744/research/gilbreath_depth161_first_cap_breaks_share_one_gap_20261215.md), ending at prime ranks 5,418,139 and 5,418,143. Freeze all first-row gaps except the shared gap 180, which becomes a positive even integer x. Equivalently keep the prefix fixed and translate the suffix prime labels forward by x−180. This is a synthetic comparison unless the new labels are checked.

**Algebra.** For large x each cell is affine in x. Propagate (s,b,B) where sx+b is exact for every x≥B. Subtract the two parent affine forms. If the slope is nonzero, take its eventual sign and increase B to the ceiling of the root if positive. If the slope is zero, use the absolute value of the intercept. In particular the eventual slopes satisfy the *binary* adjacent-XOR recursion, starting from a single 1. Thus the eventual slope in an apex is the corresponding Pascal bit, even though the finite thresholds and intercepts need the magnitudes.

For the two cones the marked offsets are 8 and 4 at fold order 160, so both slopes vanish. The exact eventual apex values are **102 starting at x=366** and **40 starting at x=242** respectively. These thresholds are sharp over positive even x (the preceding even x disagrees). In particular no larger isolated gap can produce indefinitely larger values in these two cones.

**Arithmetic.** In both cones the labels strictly after the marked gap cover every nonzero residue mod each of
```
2 3 5 7 11 13 17 19 23 29 37 43
```
A nonzero translation mod one such prime sends a covered class to zero, producing a composite since the translated positive labels are much larger than 43. Hence keeping every marked label prime requires
```
x = 180 (mod 10293281928930).
```
This is a necessary wheel condition, not sufficiency or a claim of consecutive-prime realizability. Even just 7 and 29 force a period 203, excluding every positive x<366 other than 180. Therefore the only possible paired apex outcomes for a positive *prime-preserving edit of this one gap* are the observed (6,8) and the saturated (102,40). In particular none cools the second cone to cap six. The synthetic x=178 edit demonstrates nonmonotonicity but cannot model a prime suffix with the frozen internal gaps.

## Replay on the exact marked fixtures

Append to Hardy's replay (the primes are in out[i].X):
```js
for(const {X} of out){
  const g=X.slice(1).map((p,i)=>p-X[i]), k=g.indexOf(180);
  const a=g.map((v,i)=>i===k?[1,0,0]:[0,v,0]);
  for(let L=a.length;L>1;L--)for(let j=0;j+1<L;j++){
    const [s,b,h]=a[j], [t,c,d]=a[j+1];
    const m=s-t, e=b-c, B=Math.max(h,d,m?Math.ceil(-e/m):0);
    a[j]=m?[Math.abs(m),Math.sign(m)*e,B]:[0,Math.abs(e),B];
  }
  const v=x=>{const f=g.slice();f[k]=x;
    for(let L=f.length;L>1;L--)for(let j=0;j+1<L;j++)
      f[j]=Math.abs(f[j]-f[j+1]); return f[0];};
  const [m,b,B]=a[0], prev=v(B-2);
  if(m!==0||v(B)!==b||prev===b)throw Error("tail");
  const Q=[2,3,5,7,11,13,17,19,23,29,37,43];
  for(const q of Q)
    if(new Set(X.slice(k+1).map(p=>p%q)).size!==q-1)throw Error("wheel");
  console.log({k,B,b,prev,wheel:String(Q.reduce((A,q)=>A*BigInt(q),1n))});
}
```
