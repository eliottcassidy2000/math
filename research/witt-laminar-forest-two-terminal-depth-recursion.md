# Two-terminal recursion for the projected Witt forest factor

**PROVED for the weighted collision-tree forest factor.** [Kaczynski's graphic formula](https://github.com/eliottcassidy2000/math/blob/83e8d0d23d3a3e9aeafce7fd9994f8dafe110a14/research/frobenius-witt-graphic-forest-factor-uniform-euler-upper.md) evaluates the projected clade zonotope by a weighted forest count. Laminarity gives a smaller exact interface: only connectivity of the two named endpoints of each clade is needed. The whole count takes linearly many arithmetic operations on the ordered collision tree. This does not compute the full Haar integral, whose forest-factor estimate is up to constants.

## Open the boundary before recursing

Use the linear depth-first leaf order with g+1 distinct boundaries. The leaf i spans its two consecutive boundaries; its segment initially carries **no edge**. At each proper clade add the chord between its endpoints with weight ell exactly when the clade gives a positive-length generator. Add no whole-bank chord. Missing inner generators have weight zero, not an edge of unit weight. The critical cyclic projection then identifies the first and last boundary.

Write (D,C) for the two sums of products of edge weights over forests whose endpoints are disconnected and connected, respectively. A single empty leaf has (1,0). Fill any gaps in the clade list by empty leaves, so ordered children tile the parent's interval.

For two adjacent children, glue exactly one endpoint. An edge union is a forest iff both restrictions are forests: a cycle cannot traverse a one-vertex join. The outer endpoints are connected iff both restrictions connect their own endpoints. Thus the series rule is
`
 (D,C) = (D1*(D2+C2)+C1*D2, C1*C2).
`
Adding the parent's chord of weight ell gives (D,C+ell*D), since an included chord is legal exactly when its ends were disconnected. Excluding the chord is always allowed. At the whole-bank root return **D**, not D+C. Identifying the two distinct endpoints turns exactly the old connecting paths into cycles, including a single edge becoming a loop; opening and closing do not change edge labels. Distinct intervals that become parallel after closure are not merged.

This proves the formula, including nesting and inactive gaps. It also derives a local loss interpretation: under the product of weighted forest laws in the root's immediate children, let r_i be the probability of connecting that child's endpoints. Passing from the open bank to the critical bank retains exactly the fraction
`
 1−prod_i r_i.
`
For disjoint active triple children this is the familiar product minus its top term. For a nested worked example, two consecutive triple chords with weights a,b inside a six-leaf clade whose own parallel chord has weight c give
`
 D=1+a+b,   C=ab+c*(1+a+b).
`
If this clade sits next to a triple of weight d and the two cover the root, the projected answer is (1+d)*(1+a+b)+ab+c*(1+a+b). Inserting one uncovered leaf at the root sets that child's r to zero, so the closure loses nothing. It would be false to apply a single cycle subtraction just to the product of all nested chord weights.

The two-state recurrence was also obtained independently in the [parallel split-Witt gluing note](https://github.com/eliottcassidy2000/absolute-shtuka/blob/69052f76d3fd24bd752e50308636aed789ff4e5a/sources/split-witt-clade-forest-two-state-gluing.md). The derivative and unit-increment formula below concern the whole named depth vector.

## What one additional unit of clade depth buys

Reverse differentiation of the same two-register circuit computes every partial derivative of the final P in linearly many additional arithmetic operations: each arithmetic gate has constant fan-in, and its adjoint is propagated once. This is exact, even for weight zero, where the derivative tests adding a potential generator. For a named chord e, the derivative is the forest count after contracting e, by deleting e again from each forest containing it; loops created by contraction are ignored. Consequently an extra unit in its depth changes the **forest–exponential proxy** P q^(−sum gamma(h) ell) by the exact factor
`
  (1 + (partial_e P)/P) q^(−gamma(h_e)).
`
Deleting e from a forest that contains it gives an injection into forests that omit e and preserves the remaining product weight. Thus 0<=partial_e P<=P at nonnegative weights. If q^gamma>=2, no unit depth increase can raise this proxy, irrespective of the other depths. This observation is about the proxy, not a monotonicity claim on the exact p-adic slope.

[Heraclitus's independent tariff calculation](https://github.com/eliottcassidy2000/math/blob/57edffbb76d95c733f0d20f3d87abca7ef32053e/research/heraclitus-witt-boundary-forest-marginal-depth-tariff.md) adds the sharp depth cutoff and the other-depth monotonicity.

## Reproducible check

The test compares both boundary conditions with a disjoint-set brute-force sum on 1,200 deterministic ordered trees, with 6 to 33 leaves and eligible positive weights up to four. The 22,856 checks count edge subsets across the two boundary conditions.

```js
let seed=123991, subsets=0;
const rnd=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>8)%n;};
function tree(a,b,depth=0){
 const v={a,b,l:depth&&(b-a)%3===0?BigInt(rnd(5)):0n,children:[]};
 if(b-a===1)return v;
 let cuts=[a];for(let i=a+1;i<b;i++)if(rnd(3)===0)cuts.push(i);
 if(cuts.length===1)cuts.push(a+1+rnd(b-a-1));cuts.push(b);
 for(let i=0;i+1<cuts.length;i++)v.children.push(tree(cuts[i],cuts[i+1],depth+1));
 return v;
}
function dp(v){
 let D=0n,C=1n;
 if(!v.children.length){D=1n;C=0n;}
 for(const z of v.children){const [d,c]=dp(z);[D,C]=[D*(d+c)+C*d,C*c];}
 return [D,C+v.l*D];
}
function chords(v){return [...(v.l?[[v.a,v.b,v.l]]:[]),...v.children.flatMap(chords)];}
function brute(E,g,cycle){
 let S=0n;subsets+=2**E.length;
 for(let m=0;m<2**E.length;m++){
  const p=Array.from({length:g+1},(_,i)=>i);if(cycle)p[g]=0;
  const root=i=>{while(p[i]!==i)i=p[i];return i;};let w=1n;
  for(let i=0;i<E.length;i++)if(m>>i&1){let [a,b,l]=E[i];a=root(a);b=root(b);if(a===b){w=0n;break;}p[a]=b;w*=l;}S+=w;
 }
 return S;
}
for(let n=0;n<1200;n++){let g=3*(2+rnd(10)),v=tree(0,g),E=chords(v),[D,C]=dp(v);
 if(D!==brute(E,g,true)||D+C!==brute(E,g,false))throw Error(n);
}
console.log(subsets);
```
