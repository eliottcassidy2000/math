# A certified 0.9883 Gaussian winner lower constant

The [orthogonal ordered-bin construction](./absolute-shtuka-pairwise-gaussian-many-bin-winner-0986.md) takes positive rational widths a_i satisfying a_i(A_i+a_(i+1))≥1 for i<r, where A_i is their partial sum. Its limiting square-root winner constant is at least
```
Σ_(i<r) a_i a_(i+1) / [a_(i+1)+a_i A_i(A_i+a_(i+1))]
  + a_r/(1+a_r A_r).
```
The 64 rational widths below give a constant strictly greater than **0.9883**, with every Gaussian pair law still exact by the cited construction. This improves the lower bound only. The displayed list is a witness, not a claim that optimal ordered-bin profiles or the best joint model have been found. Its common denominator may be large after incorporating the shock odds; this affects the finite sizes at which the construction is directly integral, not its limiting constant.

The list was obtained by varying positive widths and projecting to feasibility with a common scaling, then rounding each up to the nearest 1/100000. Increasing one width cannot invalidate any of these feasibility inequalities. The optimizer has no role in the proof: the following checks both feasibility and a rigorous lower bound by flooring each summand before addition.

```js
const a=[72235,66203,45452,38895,35081,31857,29682,26910,25478,24816,22666,21944,20766,20044,19300,18614,18296,17548,16968,16618,16101,15843,15345,15062,14688,14509,14508,14682,14991,15419,15940,16560,17277,18103,19025,20054,21194,22478,23918,25512,27264,29240,31474,34001,36870,40159,43964,48356,53527,59611,66926,75701,86604,100169,117419,139952,170186,212503,274458,370884,534237,850804,1615310,4553647].map(BigInt);
const D=100000n,S=10n**14n;
let A=0n,L=0n;
for(let i=0;i<a.length;i++){
 const b=a[i],c=a[i+1];A+=b;
 if(c!==undefined){
  if(b*(A+c)<D*D)throw [i,"negative count"];
  L+=S*D*b*c/(D*D*c+b*A*(A+c));
 }else L+=S*D*b/(D*D+b*A);
}
if(L!==98831895747955n||10000n*L<=9883n*S)throw L;
```

For comparison, the rigorous [conditional odds upper bound](./absolute-shtuka-pairwise-gaussian-winner-exact-conditional-odds-gap.md) is π/2−0.158. The gap between those bounds still concerns joint rival-count feasibility across thresholds, rather than any individual Gaussian pair.
