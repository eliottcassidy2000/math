# Minimal split repairs: exact two-mark count and the rational-member inventory

Let \(q\) be odd and let \(d\ge2\) be a power of two dividing \(q-1\). For banks over \(\mathbf F_{q^2}\) with **two ordered marks**, the [known sharp size](https://github.com/eliottcassidy2000/math/blob/87cac329f2e02dcc7e9de06412859dfaa7fd3da2/research/ramanujan_two_mark_projective_descent_norm_and_exact_repair_fields.md) for minimum repair multiplier \(d\) is \(2d+2\). At this size the number of marked classes is exactly
\[
\begin{cases}
(q-1)/4,&q\equiv1\pmod4,\\
(q+1)/4,&q\equiv3\pmod4\ \ (d=2).
\end{cases}
\]
For \(d\ge4\), adding the missing eigenpoint and naming the two eigenpoints gives a **bijection** from the [size-\((2d+1)\) minimal unmarked split census](https://github.com/eliottcassidy2000/math/blob/129aef781e6ddbec1bc188909c1c0df18926b2a2/research/pgl2_quadratic_repair_degree_sharp_unmarked_split_bank_20261214.md) to this census. Forgetting the two marks without deleting a point instead makes the bank descend immediately. Deleting one endpoint and forgetting both marks is a different operation from simply forgetting the marks.

## Parameter count on the two-mark slice

Normalize the marks to \(0,\infty\). Choose a stabilizing lift with norm order exactly \(d\) by taking an odd power of a minimum-2-part lift. It is \(x\mapsto a x^q\); denote its norm multiplier by \(\zeta\). On the nonzero finite points its square has orbit length \(d\). Since \(d\) is even, the lift itself has orbit length \(2d\) there. A minimal bank therefore consists of one such orbit and the two marks. Scaling the initial point of the orbit to 1 gives
\[
B=\{0,\infty\}\cup H\cup aH,\qquad H=\langle\zeta\rangle,\qquad N(a)=\zeta.
\]
Multiplying the lift by \(H\), which preserves the bank, multiplies its norm by a square in \(H\). Every primitive generator differs from a fixed primitive \(\zeta\) by such a square, so one norm fiber suffices.

A scaling preserving the unnamed set either lies in \(H\) or exchanges the two cosets, the latter exactly when \(a^2\in H\). In that exceptional case the scaling by \(a\) is itself allowed and turns the lift into pure Frobenius, so discard the parameter. Otherwise the marked stabilizer is exactly \(H\) and all its lift norms are \(\zeta^{2i+1}\) of order \(d\); the minimum multiplier is indeed \(d\).

Since \(H\subseteq\mathbf F_q^*\), \(a^2\in H\) forces \(a^q=\pm a\). In the rational case one needs \(a^2=\zeta\); in the trace-zero case \(a^2=-\zeta\). When \(q\equiv1\bmod4\), exactly one of those cases supplies two parameters in the norm fiber (depending on the square class of \(\zeta\)). When \(q\equiv3\bmod4\), \(d=2,\zeta=-1\); neither equation has roots of the required kind. Thus there are \(q-1\) or \(q+1\) good parameters. Two good parameters describe equivalent ordered-mark banks precisely when \(a'H\) equals \(aH\) or \(a^{-1}H\), because the equivalence must scale the coset containing 1 to one of the two. The fixed norm reduces this to \(a'\in\{a,-a,\zeta/a,-\zeta/a\}\), four distinct parameters. This proves the count.

For \(d\ge4\) the intrinsic eigenpoint argument in the [unmarked minimal-size theorem](https://github.com/eliottcassidy2000/math/blob/129aef781e6ddbec1bc188909c1c0df18926b2a2/research/pgl2_quadratic_repair_degree_sharp_unmarked_split_bank_20261214.md) identifies the two sublines and both eigenpoints from the smaller unmarked bank. Adding the missing one gives the ordered pair, unique up to reversing the labels: \(x\mapsto a/x\) exchanges the labels and preserves the unnamed set. Conversely deleting either named member gives the same unmarked class up to that reflection. On forgetting the labels *without deleting*, the reflection is allowed and its composition with \(a x^q\) is \(1/x^q\), a Frobenius lift of order two. So the unmarked augmented bank descends. All assertions in this paragraph are about the split minimal slice; they do not classify the nonsplit \(4d\) boundary.

## Every repaired chart has a single long Frobenius orbit

In either presentation retaining the size-optimal obstruction (unmarked \(2d+1\) for \(d\ge4\), or ordered-mark \(2d+2\) for \(d\ge2\)), the relevant stabilizer is \(H\), abelian and commuting with the return. There are \(d\) stabilizing lifts, all with norm order \(d\). By the [chart inventory rule](https://github.com/eliottcassidy2000/math/blob/b3b8853775a092df6d92b3750a7bbfcc06fb3a8f/research/pgl2_frobenius_all_extension_fixed_powers_cross_ratio_20261214.md#stable-classes-versus-descended-charts-exact-counts-in-every-extension), a relative multiplier not divisible by \(d\) admits no chart. Each multiple admits exactly \(|\mathrm{PGL}_2(\mathbf F_q)|\) coordinate charts, in \(d\) rational projectivity classes of equal size. Every such chart has the same rational-member count: one in the unmarked presentation, two in the marked presentation. The other \(2d\) points have **exact degree \(2d\) over the base field**: every lift permutes those points in a single \(2d\)-cycle (its square is primitive on both cosets). This differs from the [even two-cycle inventory](https://github.com/eliottcassidy2000/math/blob/28c93f377f5651a3eef251680838b4a416239335/research/pgl2_binary_two_cycle_full_stabilizer_and_chart_fixed_mark_inventory_20261214.md), where two repaired charts can offer different numbers of rational members.

**Archive transfer.** The [rooted chart inventory](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-cycle-observations/frobenius-two-cycle-rational-mark-inventory.md) keeps the rational slots rather than just descent existence. [Ordered-mark saturation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-cycle-observations/frobenius-ordered-mark-saturation.md) distinguishes deletion from forgetting an ordered mark. [Tate thickness](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/tate-thickness/README.md) motivates retaining return order beyond the scalar comparison. Here every statement is about these finite chart actions.

The replay verifies normal forms, scaling classes, and the long cycle in the finite fields based at \(q=3,5,7,9,13,17\).

```js
console.log((() => {
function check(p,h,poly){
 const Q=p**(2*h),q=p**h,F=Array.from({length:Q-1},(_,i)=>i+1);
 const mod=x=>((x%p)+p)%p;
 function mul(a,b){let v=Array(4*h-1).fill(0);for(let i=0;i<2*h;i++)for(let j=0;j<2*h;j++)v[i+j]=mod(v[i+j]+(Math.floor(a/p**i)%p)*(Math.floor(b/p**j)%p));for(let t=v.length-1;t>=2*h;t--)for(let i=0;i<2*h;i++)v[t-2*h+i]=mod(v[t-2*h+i]-v[t]*poly[i]);return v.slice(0,2*h).reduce((s,x,i)=>s+x*p**i,0);}
 function pow(a,k){let x=1;for(;k;k=Math.floor(k/2),a=mul(a,a))if(k%2)x=mul(x,a);return x;}
 const out=[];
 for(let d=2;(q-1)%d===0;d*=2){
  const z=F.find(x=>pow(x,d)===1&&pow(x,d/2)!==1), H=Array.from({length:d},(_,i)=>pow(z,i)), A=F.filter(x=>pow(x,q+1)===z);
  const good=A.filter(x=>!H.includes(mul(x,x))), classes=new Set();
  for(const a of good){
   const X=H.concat(H.map(x=>mul(a,x))), XS=new Set(X), norms=new Set();
   for(const b of X)if(X.every(x=>XS.has(mul(b,x))))norms.add(b);
   if(norms.size!==d)throw Error("scaling");
   for(const b of norms){let v=1,len=0;do{v=mul(a,mul(b,pow(v,q)));len++;if(len>2*d)throw Error("cycle");}while(v!==1);if(len!==2*d)throw Error("incomplete");}
   let key=null;
   for(const b of X){const sig=X.map(x=>mul(x,pow(b,Q-2))).sort((x,y)=>x-y).join(",");if(key===null||sig<key)key=sig;}
   classes.add(key);
  }
  const want=(q+(q%4===1?-1:1))/4;if(classes.size!==want)throw Error("count");
  out.push([d,classes.size]);
 }
 return [q,out];
}
return [[3,1,[1,0]],[5,1,[2,0]],[7,1,[1,0]],[3,2,[2,1,0,0]],[13,1,[11,0]],[17,1,[14,0]]].map(x=>check(...x));
})());
```
