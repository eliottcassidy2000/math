# The common visible lattice for every route through all three Hoffman–Singleton charts

**Exact finite result.** Start with an integer vector in the saturated 147-dimensional visible lattice of one chart of the [three-chart Hoffman–Singleton system](https://github.com/eliottcassidy2000/math/commit/531e5cfb41a9826072342e5c72e227d468c498e9). Require its transport along **every** route, including the return loop, to land integrally in the destination chart. The finite quotient by the vectors satisfying that requirement is

    (Z/2)^20 ⊕ (Z/3)^76 ⊕ (Z/5)^2.

Thus there are 98 independent residue constraints. In particular the two ternary cuts each have rank 48, but their combined rank is 76, not 48 or 96. At five, either cut and the loop give different one-dimensional tests; any two already give the complete two-dimensional obstruction. This is different from [one-pair transport](https://github.com/eliottcassidy2000/math/commit/348e9a9324a0de27972dd438efde437cca4d156b), the [full-input return](https://github.com/eliottcassidy2000/math/commit/569ae21e32dd5c3ec2a01a1b010ffa18ad4369da), and the saturated lattice spanned by the literal incidence triangles.

## Explicit route numerators

All charts have size 175. Fix one state half as source. Let B be its Gram M^T M for either of the two outgoing adjacency blocks M; its eigenvalues are 100,25,9,0. Denote the visible subspace by V, with the zero eigenspace excluded. The positive polar map of M in a singular band is M divided by its singular value. The [three-chart return signs](https://github.com/eliottcassidy2000/math/commit/531e5cfb41a9826072342e5c72e227d468c498e9) give holonomy H acting as +1 on B=100 and B=9, and −1 on B=25.

Along any path, a reverse edge cancels its forward edge on V. The remaining path in a triangle differs from the direct route only by powers of the loop, with H²=I. Therefore there are just five distinct tests besides source integrality: H, and the two direct maps each with and without H. They have the following integer numerators:

    H = [25(17I−B)+13J]/200      on V
    Q_M = [5M(49I−B)+18J]/600
    Q_M H = [20M(19I−B)+96J]/600.

For H check the three visible scalars; J has eigenvalue 175 on the constant vector and vanishes elsewhere. The other formulas are exact on the entire ambient space when extended by zero on the invisible kernel. They follow by evaluating each expression on B=100,25,9,0, using M1=10·1 and that M vanishes on the kernel. Hence only primes 2,3,5 need testing.

## Restriction before taking the joint image

Use the [state-to-state projector numerator](https://github.com/eliottcassidy2000/math/commit/348e9a9324a0de27972dd438efde437cca4d156b), P=X^T X, where X=75 times the signed partial isometry. Its denominator is 5625, so a vector of ambient integral coordinates represents a source integral visible vector precisely when P x is divisible by 5625; its projected output is then the desired vector. The five numerators act on the visible input. For the holonomy numerator (whose given extension is not zero on the invisible modes), the distinction between an input x and its projection is addressed below.

At p=2 the projector denominator is a unit; multiply all five matrices by P, which parametrizes the full visible source lattice locally up to a unit. Reduce the joint numerator modulo 8: it has twenty pivots of valuation 2 and no earlier pivots, giving (Z/2)^20.

At p=3 the holonomy denominator is a unit, so discard that test. The four polar matrices vanish on the invisible space, so first impose the source-projector congruence modulo 9 by the tracked column reduction. The restricted stack modulo 3 has 76 unit pivots.

At p=5 impose the source-projector congruence modulo 625. The shorter holonomy numerator can be used directly on the projector-constrained input. Indeed P/5625 is the identity on the visible part and the kernel correction differs by (17/8)(I−Pi), a matrix integral at p=5 on the projector-constrained input. Consequently the shorter mod-25 computation gives the same congruence on x as on its projection. The joint stack has two valuation-one pivots and no unit pivots. Each pair selected from the two direct maps and the return has those same two pivots, while every one separately has one.

The local outcomes are a joint image, not a sum of three estimated indices. The S_3 chart action makes the quotient independent of which chart is the source.

## Exact replay

Use arrays S,R from [Hadamard's metagraph replay](https://github.com/eliottcassidy2000/math/commit/fac7fd42106716904336c9579b86a629b7cb5b3f) through the relation matrix, and the helper smith(A,p,e,B,b,restrict) of [the visible lattice elimination](https://github.com/eliottcassidy2000/math/commit/348e9a9324a0de27972dd438efde437cca4d156b). Give separate scopes to the two original bodies and take only that helper from the latter. This block gives all the matrices and verifies joint pivots directly.

```js
{
const par=Array(350).fill(-1),queue=[0];par[0]=0;
for(const s of queue)for(let j=0;j<350;j++)if(R[s][j]===1&&par[j]<0){
 par[j]=1-par[s];queue.push(j);
}
const U=queue.filter(i=>par[i]===0),V=queue.filter(i=>par[i]===1);
const X=U.map(i=>V.map(j=>R[i][j]===1?12:R[i][j]===6?7:-3));
const B=V.map(i=>V.map(j=>i===j?10:R[i][j]===5?1:0));
const P=V.map((_,i)=>V.map((_,j)=>X.reduce((s,r)=>s+r[i]*r[j],0)));
const Z=B.map((r,i)=>r.map((x,j)=>25*(17*+(i===j)-x)+13));
const M=[U.map(i=>V.map(j=>+(R[i][j]===1))),
 Array.from({length:175},(_,e)=>V.map(i=>+S[i].includes(e)))];
const mul=(a,b)=>a.map(r=>b[0].map((_,i)=>r.reduce((s,x,j)=>s+x*b[j][i],0)));
const reads=M.map(m=>{
 const c=mul(m,B);
 return [m.map((r,i)=>r.map((x,j)=>5*(49*x-c[i][j])+18)),
         m.map((r,i)=>r.map((x,j)=>20*(19*x-c[i][j])+96))];
});
const stack=[...Z,...reads.flat(2)],want={2:"0,0,20,155",3:"76,99",5:"0,2,173"};
for(const [p,e,b] of [[2,0,3],[3,2,1],[5,4,2]]){
 const numerators=p===3?stack.slice(Z.length):stack;
 const src=e?smith(P,p,e,numerators,b,true)[1]:mul(numerators,P);
 const got=smith(src,p,b)[0];
 if(String(got)!==want[p])throw Error([p,got]);
}
for(const pair of [[Z,reads[0][0]],[Z,reads[1][0]],[reads[0][0],reads[1][0]]]){
 const src=smith(P,5,4,pair.flat(),2,true)[1];
 if(String(smith(src,5,2)[0])!=="0,2,173")throw Error("five-adic pair");
}
}
```

This is a finite signed matrix gluing constraint, not a universal transport theorem for hypothetical larger Moore graphs and not an absolute-shtuka construction.
