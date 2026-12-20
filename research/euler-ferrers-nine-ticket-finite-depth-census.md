# Nine-ticket overlap: full deficit-tail census through five digit rows

The [infinite optimality proof](https://github.com/eliottcassidy2000/math/blob/8c8db701b30a80e1ab4e5d2a477e1ca6734ebe36/research/euler-ferrers-nine-ticket-overlap-global-optimum.md) shows (2,3,4) wins at r=1/8. Exact finite sweeps show it also wins at **every rounding tolerance through digit depth five**. It ties (1,3,5) at depth one and is strictly better somewhere than every other bank at each tested depth 2–5. This does not prove finite-depth optimality for all h.

At depth h, write S_h(D) for the distinct integers represented by h digits of D in base 8. Scaled by 9·8^h, the attainable budgets are the points 7s, s in S_h(D). The final interval, from the largest point to the upper budget bound, has length 9. The measure of the deficit tail, in these integer units, is the sum of max(g−u,0) over all consecutive gaps g including that final interval. Each difference of two tails is piecewise linear with knots in the union of gap lengths, so testing only these exact knots verifies the entire continuum of tolerances. No grid approximation to the uniform budget is needed.

For (2,3,4) the first-row digits {0,2,3,4,5,6,7,9} form a complete residue system mod 8. The residue of a scaled digit sum reads off its last digit, so stripping that digit proves `|S_h|=8^h` at every depth. This is distinct from full infinite representability; the residue can be unique in the finite bank even though first-row hulls overlap.

```js
const banks=[[1,1,7],[1,2,6],[1,3,5],[1,4,4],[2,2,5],[2,3,4],[3,3,3]];
const digits=a=>[...new Set(a.reduce((s,v)=>[...s,...s.map(x=>x+v)],[0]))];
function gaps(a,h){
  let s=[0];
  for(let i=0;i<h;i++)s=[...new Set(s.flatMap(x=>digits(a).map(y=>8*x+y)))];
  s.sort((a,b)=>a-b);
  let g=s.slice(1).map((x,i)=>7*(x-s[i]));
  g.push(9*8**h-7*s.at(-1));
  return g.sort((a,b)=>b-a);
}
function tail(g,u){return g.reduce((s,x)=>s+Math.max(0,x-u),0);}
for(let h=1;h<=5;h++){
 const best=gaps(banks[5],h);
 for (const a of banks){
   const other=gaps(a,h);
   let strict=false;
   for(const u of new Set([0,...best,...other])){
     const b=tail(best,u), o=tail(other,u);
     if(b>o)throw Error([a,h,u]);
     if(b<o)strict=true;
   }
   if (strict !== (a!==banks[5] && !(h===1 && a===banks[2])))
     throw Error(['unexpected tie',a,h]);
 }
}

```

The separation-based finite-depth padding formula does not apply automatically at r=1/8 because the first-row hulls can overlap. This result concerns the synthetic spend model, not prime differences.
