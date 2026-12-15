# Pay one guard cell instead of reading the late satellite's exact height

For the 248-gap cluster at \(k=10{,}655{,}463\), [the late part of the actual cap-four guard](https://github.com/eliottcassidy2000/math/blob/da58da3083c887ec1db6e246787c15f4b3e8a617/research/gilbreath_two_sided_cap_guard_exact_plateau_budget_20261215.md#new-frontier-the-248-gap-neighborhood-after-ten-million) has two plateaus, \([96,97]\) at relative depth 3 and \([104,108]\) at depth 4 above the depth-172 baseline. Its positive-depth budget is \(5+9=14\). Keeping that exact guard valid on the supplied residue/cap fiber requires one named height: check that \(k+98\) reads 4. **Alternatively, extend the first plateau to \(k+98\) and return to shallow at \(k+99\): the same guard then works on all completions, with just one extra guard cell.** The exact local budgets are 14 for the actual optimum and 15 for a single guard valid on the entire supplied fiber.

## Scope and exact profile

Re-sieve around the real anchor prime 191913031 and take depth-172 entries ending at offsets 89 through 117. Allow **all thirteen** 0/4 entries to toggle independently, not just the three previously marked sites. Keep other entries exact. Only the untoggled input is claimed prime-derived. Exhaustive folding of all 8,192 completions gives the following complete profile within the triangle based on this supplied strip. Write \(a,b,c\) for the flips at 95,98,108. For a column \(j\) write \(B_j\) for one plus its deepest violation of cap four, measured relative to 172, or zero if it has none.

- At 96 and 97, \((B_{96},B_{97})=(2,3)\) if \(a=0\), and \((1,1)\) if \(a=1\).
- \(B_{98}=3b\). In the original guard the two descent cells at depths 173 and 174 in this column are both 6 exactly when \(b=1\).
- At 104–107, \(B=(2,1,1,1)\) for all completions. \(B_{108}=4(1-c)\).
- Every other column in the supplied triangle has \(B=0\). The ten other toggle marks change none of these profiles.

These are profiles of complete cones inside the specified strip; the short rows cannot be extended past its boundary by assumption. Neighboring columns not in the audit must have their baseline verified as in the original guard.

## Price with and without marks

For any collection of alternatives, a single guard template must dominate the pointwise maximum of their \(B\) profiles. This condition is also sufficient with the [right-descent seam check](https://github.com/eliottcassidy2000/math/blob/da58da3083c887ec1db6e246787c15f4b3e8a617/research/gilbreath_two_sided_cap_guard_exact_plateau_budget_20261215.md). Taking the maximum here extends precisely the first plateau by one cell. The gap of at least five empty columns between the two late required runs is larger than the shorter plateau height, so merging cannot decrease the cost. This gives the rigorous optimum of 15 in this guard template and guarantees the descent at 99. If the earlier 129-cell guard is supplied and kept fixed, the corresponding combined budget is 144 instead of 143; certification of the remaining shallow baseline is still separate.

More fully, conditional on all mark values, the optimal individual template cost is
\[
 (6\text{ if }b=1,\ \text{otherwise }5-2a)+(9-3c).
\]
For \(b=1\) one height-three plateau covering 96–98 costs 6; a split costs at least 7. For \(b=0\) the two-column optimum costs 5 or 3. The second packet costs 9 or 6 according to \(c\). Thus checking only the actual \(98=4\) is sufficient to retain the original prescribed guard; the other signs can make it smaller but cannot invalidate it. Taking the extra positive-depth cell avoids needing that height mark if only the existence of a sound common guard matters.

This is a geometric-cell budget, not a claim that a guard cell is cheaper than an exact raw-prime read. [The earlier two-depth query test](https://github.com/eliottcassidy2000/math/blob/fa65f16d1df4bf136031961664005eec48dce165/research/gilbreath_248_satellite_collar_exact_two_depth_read.md) instead keeps the same horizontal horizons for every column. The [shared mixed-collar flag](https://github.com/eliottcassidy2000/math/blob/d10423da143ab74b7c86d63de47df4296e4ed301/research/gilbreath_mixed_collar_slide_exact_shared_flag.md) prompted keeping the physical toggles fixed, and the [marked endpoint atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/c99df1a512543115f98d61c957557eac5aa013f4/abstract-concepts/fixed-endpoint-collars-and-marked-exception-addresses.md) prompted testing the point where the guard returns shallow, not merely its maximum depth.

## Replay

~~~js
const P=191913031,lo=P-12000,hi=P+12000,flag=new Uint8Array(hi-lo+1);for(let d=2;d*d<=hi;d++){let prime=true;for(let j=2;j*j<=d;j++)if(d%j===0){prime=false;break;}if(prime)for(let k=Math.max(d*d,Math.ceil(lo/d)*d);k<=hi;k+=d)flag[k-lo]=1;}const ps=[];for(let i=lo;i<=hi;i++)if(!flag[i-lo])ps.push(i);let z=ps.indexOf(P),x=ps.slice();const fold=x=>x.slice(1).map((v,i)=>Math.abs(v-x[i]));for(let i=0;i<172;i++)x=fold(x);const y=x.slice(z-172+89,z-172+118);const apex=x=>{while(x.length>1)x=fold(x);return x[0];};
const I=y.flatMap((v,i)=>v===0||v===4?[89+i]:[]);
for(let m=0;m<2**I.length;m++){
 let row=y.slice(),B=Array(row.length).fill(0);
 I.forEach((j,i)=>{if(m>>i&1)row[j-89]=4-row[j-89]});
 for(let d=0;row.length;d++,row=fold(row))row.forEach((v,i)=>{if(v>4)B[i+d]=d+1;});
 const bit=j=>(m>>I.indexOf(j))&1, expected=Array(y.length).fill(0);
 for(const [j,v] of [[96,2-bit(95)],[97,3-2*bit(95)],[98,3*bit(98)],
                     [104,2],[105,1],[106,1],[107,1],[108,4*(1-bit(108))]])expected[j-89]=v;
 if(String(B)!==String(expected))throw Error(m);
}
console.log(2**I.length);
~~~
