# Frankl six-column certificate: orbit compression and the exact optimal weight

Extend [Gauss's closure-exact six-column exclusion](https://github.com/eliottcassidy2000/math/commit/2c14655a8ecc58d260f075452cab0176fce57612). This concerns that same relaxed terminal test, not the remaining five-column branch or the universal 161 bound.

1. The local oracle requires only **2,606,844** actual labeled-slice representatives, not 41,054,146. It preserves all six local table sizes and the exact weighted exclusion at 4:1.
2. For the same relaxation, when active and inactive point weights are nonnegative and normalized to sum to one, the **unique best common weight ratio** for g=14,15,16 is **165:29**. At those integer weights the exact minimum surpluses are **2388, 5028, 7900**. The smallest normalized margin is 2388/194=1194/97, versus 8/5 at 4:1.

## Exact orbit quotient

An independent compatible family in three ternary pairs is three slices (A,B,C) for blank, left and right on one fixed pair. Act on the remaining two pairs by their interchange and their two independent endpoint swaps; this is a group of order eight preserving compatible union, occupancy and every local projection/cheap-mask weight. First take the least mask A in its orbit (102 choices). Then take the lexicographically least ordered pair (B,C) under the stabilizer of A and the outer pair's endpoint switch. The latter simply sorts B,C. Thus the outer pair need not be interchangeable with the other coordinates for the reduction.

Replace the nested family loop in Gauss's exactTypes by the equivalent header and close the additional outer brace after the body:

```js
const perm=[];
for(let swap=0;swap<2;swap++)for(let fl=0;fl<4;fl++){
  perm.push(Array.from({length:9},(_,i)=>{
    let x=i%3,y=i/3|0;if(swap)[x,y]=[y,x];
    if(x&&(fl&1))x=3-x;if(y&&(fl&2))y=3-y;
    return x+3*y;
  }));
}
const image=(m,g)=>{let z=0;for(let i=0;i<9;i++)if(m>>i&1)z|=1<<g[i];return z;};
const central=allowed.filter(a=>perm.every(g=>a<=image(a,g)));
let boxes=0;
for(const a of central){
  const stab=perm.filter(g=>image(a,g)===a);
  for(const b of allowed)if(ok[a*512+b])for(const c of allowed)
    if(b<=c&&ok[a*512+c]&&stab.every(g=>{
      let h=image(b,g),l=image(c,g);if(h>l)[h,l]=[l,h];
      return h>b||(h===b&&l>=c);
    })){
    // unmodified Gauss loop body
  }
}

```

The resulting six signature sizes are 19,139,189,193,193,207, and the original terminal replay still returns (8,72,144) at (w,v)=(4,1). This is an exact symmetry quotient of all physical local rows, not another compression relaxation.

## Sharpness of the selected dual weight

Run the unchanged terminal arithmetic at (w,v)=(165,29); it returns (2388,5028,7900), with minimizers having z=b=0 and (Z,c,D) respectively (16,12,16), (15,13,15), (14,14,14). Thus the common minimum is 2388.

For an upper bound on what any other weight can certify in this *same* relaxation, two feasible relaxed profiles in ground 14 suffice. They have charge vectors (active,inactive)

    (44,−168) and (−14,162).

For the first profile take z=b=0 and (Z,c,D)=(16,12,16); use the 8w alternative per unaccounted expensive mask. The terminal test takes a minimum, so this alternative is an upper bound on the profile's score at every weight. For the second profile the local DP at (6,1), with the two occupancies carried separately, gives z=Z=19,b=12,c=0,D=19 and local active/inactive charges (268,528). Substituting the terminal constants gives (−14,162), with no unaccounted expensive mask. This profile is feasible in the local relaxation independently of the chosen weights. To reproduce it, store (wu+vI,u,I) instead of just the scalar DP value in checkWeight, where an individual trace contributes (u,I)=(4A+I_active, r(4z+b)); break ties as in the original code by retaining the first minimizer.

The minimum normalized certificate is therefore bounded above by

    min(44w−168v, −14w+162v)/(w+v).

For v>0 the first ratio strictly increases in w/v and the second strictly decreases; they meet at 165/29 and the resulting maximum is 1194/97. The axes are worse. The exact terminal replay attains that upper bound (also verifying that grounds 15 and 16 do not bind there). This optimizes only this two-weight relaxed certificate family: it is not an assertion of physical attainability or of a global Frankl bound.
