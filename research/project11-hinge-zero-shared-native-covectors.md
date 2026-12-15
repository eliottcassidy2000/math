# No nonzero numerical phase read is shared by two separations

[The address-only reservation result](https://github.com/eliottcassidy2000/math/blob/465596028af5b0bb1c10d333d6c09c87a51890d9/research/project11_hinge_projected_alias_fixed_address_budget_20261215.md) allows a covector to be selected after naming the separation t. Freeze the numerical covector too, in the actual native ordered coefficient basis at absolute phase a. A membership read is admissible only if it is in that phase's normal plane for every candidate chart. In this model **any two distinct t already forbid every nonzero read at every phase**. This includes both actual aliases of the 475-report chart. It is a rank obstruction, not a larger finite Hamming budget.

Let N(a,t) be the native normal plane of the ratio stratum (a,a+t). The exact source replay gives dim(N(a,t)+N(a,t'))=4 for all five a and all six unordered distinct t,t'. Thus each phase offers four disjoint two-dimensional covector spaces (apart from their common zero). Their union spans dimension five. Dually the two underlying three-dimensional affine planes at any single phase meet in an affine line: all four membership offsets are jointly soluble because the four independent equations have full row rank. This statement uses phase-local native planes, not a comparison of covectors in different initial gauges.

There are two distinct repairs:
- [Euclid's q₄ mod 5 or the conditional u=0 marker](https://github.com/eliottcassidy2000/absolute-shtuka/commit/0b6ba729030ebfe6ecb87417e2e84a6bc9bec501) names the separation first. Then the known-center schedule applies.
- A bank can reserve separate fixed numerical slots for each candidate, treating a slot as unused unless its covector is a valid consequence for the true chart. No nonzero slot serves two candidates. The sharp total for k candidates is therefore k·(2D+(D mod 2)): sum the known-center lower bounds and concatenate optimal typed banks. This assumes the chart is supplied at decoding so irrelevant slots can be dropped. It is not a lower bound on observers using unrestricted linear probes or cross-phase measurements to infer the chart.

From [Erdős's input census](https://github.com/eliottcassidy2000/math/blob/e38af62fa406aad9058ae5372a1a3470f9af720e/research/project11_actual_frobenius_offset_three_named_reads_20261215.md), each row holds the pulled-back form, offset, and native form; use the native form at index 6. The following block can be inserted just before `const X=Table.find` in that replay, after running its pinned generator. The literal table below gives smaller rank certificates independent of recomputing the ratio census.

```js
const fixed=Array.from({length:5},(_,a)=>ds.slice(1).map(t=>{
 const U=Table.find(z=>z.d===0&&z.t===t).phases[a].map(v=>v[6]);
 return [U[0],U.find(v=>rank([U[0],v])===2)];
}));
for(let a=0;a<5;a++) {
 if(rank(fixed[a].flat())!==5)throw Error("total span");
 for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)
   if(rank([...fixed[a][i],...fixed[a][j]])!==4)throw Error("shared direction");
}
console.log(JSON.stringify(fixed));
```

Literal basis table in order a=0,…,4 and t=1,…,4:
```
10210/42201  31110/34101  42110/42301  13110/30401
32210/34001  41210/11401  02100/34010  01210/12401
00100/14041  32110/43001  40010/13201  10000/00401
02310/43201  42010/40201  42310/32001  31010/33201
10000/04401  11310/11301  11210/02301  32100/42041
```

Archive routes: [Fano/non-Fano integral registers](https://github.com/eliottcassidy2000/math/commit/2b87bcca1ea4b00ed8e521de00133153f2043bb5) separate intersection rank from labels, [old nilpotent operator reconstruction](https://github.com/eliottcassidy2000/math/blob/20f21c8f7ab4291335c4eaf87aa7fdd415b9de52/research/project11-witt-elimination-radix-leading-witness.md) separates observer visibility from survival under the next source operator, and [weighted tail cover](https://github.com/eliottcassidy2000/math/commit/115de613d181ef4e53fb699f9c3c17a2d94caee1) suggests pricing the union only after checking whether any marked measurement can serve two branches.
