# Exact finite-depth spare-read plateau, uniform in the outlier budget

The [one-spare theorem](https://github.com/eliottcassidy2000/math/blob/70872446d564dcce500d27fd0cb4dfcd59f2093f/research/rule126-optimal-one-spare-read-all-outliers.md) and [Shannon's all-spare limiting classification](https://github.com/eliottcassidy2000/math/blob/deaa55ca6945b724900f7ecedec4dbd24b113679/research/rule126-outlier-banks-all-spare-reads-saturate-at-one.md) can be made uniform in the number of bad reads and in the number and location of additional reads. This is an exact theorem for the local weighted minimax problem, not the actual orbit errors or the full nonlinear minimax problem.

Fix r in the certified Rule 126 interval 1.63203 < r < 1.63205, b in a compact interval, and require the depths k=N−a to satisfy k+b≥δ>0. Use unnormalized weights W_N(a)=r^a(N+b−a)^2, and write G_N(T) for their sum divided at each site by the two absolute spacings. The local error cost is max over deletions of 2e reads of the least G_N of a surviving triple. The common-set formulation and exact dual interpolation argument are in the linked one-spare paper.

**Theorem.** There is a buffer M₀ depending only on the compact b-range, δ and the r interval. For every e≥1 with N−2e≥M₀, and *every feasible bank size* at least 2e+4, the exact optimum is

    G_N({2e, 2e+1, 2e+6}).

The complete set of minimizers consists of the legal supersets of the six one-spare cores: put s=2e−2, include 0,…,s−1 and s+{0,1,2,3,8,j}, where j∈{5,6,7,9,10,11}. Extra offsets may even depend on N. Divide the displayed optimum by N² if using the normalized convention.

## A uniform suffix comparison

After shifting a suffix by a₀ the weights satisfy W_N(a₀+j)=r^a₀ W_(N−a₀)(j). For M=N−a₀ and any fixed j, W_M(j)/M²→r^j uniformly on the compact parameter ranges. A triple with largest j contributes at least r^j(M+b−j)^2/(M²j(j−1)). This tends uniformly to infinity whenever j→∞ and M→∞: for j≤M/2 use a fixed positive lower bound on (M+b−j)/M, and for j>M/2 use δ² and j≤M+O(1). For bounded j≥13 its limiting lower bound is already strictly greater than G(2,3,8), since r^13/156>G(2,3,8) and r^j/[j(j−1)] is increasing for j≥13. Thus one eventual M threshold works for *all* legal suffix offsets. On the finite remaining set strict comparisons persist by uniform convergence. In particular among triples restricted to j≥2, the unique cheapest is {2,3,8}; and the affordable-triple hypergraph through that benchmark is the same 51-edge hypergraph as in Shannon's certificate, with precisely the six named inclusion-minimal cores after allowing two deletions.

## Lower bound and necessity

Delete the bank's reads at offsets 0,…,s+1, using at most 2e deletions. Every surviving triple has offset ≥s+2, so the uniform suffix comparison at a₀=s gives the sharp lower bound and its unique equality triple. If any offset in 0,…,s+1 was absent, the adversary has a spare deletion and can delete s+2 as well, defeating equality. Therefore every optimizer must contain the full prefix. Now spend s deletions on 0,…,s−1 and the remaining two in the shifted suffix. That suffix must contain one of the six certified cores. The argument applies even to offsets that grow with N.

## Upper bound, with no e-dependent convergence step

For e=1 the affordable hypergraph suffices. Induct by prepending one zero to the shifted previous bank, keeping four common good reads in the test for the one-spare core. A new shared four-set {0,k,j,i} is handled as follows:

- If k≥2, replace 0 by 1.
- If k=1 and j≥3, replace {0,1} by {1,2}.
- If k=1 and j=2, read {0,1,2} itself.

In the first two cases the corresponding triples in the old set cost at least the new ones: increasing the smallest offset, or shifting both smaller offsets one step, decreases the appropriate denominators and increases the weights, with other terms unchanged or increased. The case replacing 0 and 1 but keeping only one of them in the triple just increases that triple's smallest offset. The weights are increasing through every offset used by the core because every depth there is ≥N−s−11, which can be taken uniformly large. For the third case, G_N({0,1,2})<G_N({3,4,9}) for all sufficiently large N, by the strict limiting comparison 3.4639<r·2.9910. The translated active triple has offsets at least {3,4,9}; common translation only increases its weights, leaving denominators unchanged. This proves the comparison at every prepend with the same buffer. With the full prefix built, adjoining any extra reads cannot worsen the cost: any common set of the enlarged bank still contains at least four good reads from the core.

The archive distinctions are useful here: [retiming guards](https://github.com/eliottcassidy2000/math/blob/11c9a2a6922985d9c5ca035abc301aa6203f8e1c/research/gilbreath-quartic-guard-placement-retiming-and-eleven-waiver-profile.md) suggests translating the complete budget rather than its limiting value; the [mixed Pascal seam](https://github.com/eliottcassidy2000/math/blob/5b99766fc40575aff75e4738d2381b06cdc25d47/research/gilbreath-mixed-pascal-seam-near-primorial-scale.md) suggests preserving the exact named witness; the [24-cell invariant-line obstruction](https://github.com/eliottcassidy2000/math/blob/ac7581aa2e02219d8c75495fb3e3f6f91f8c0551/research/twenty-four-cell-no-regular-s4-action-hurwitz-comparison.md) distinguishes an invariant carrier from extra labels. Here extra depths can vary without moving the active carrier. This proves no statement about Rule 30 or actual prime gaps.

## Rational replay for the one finite core

```js
console.log((() => {
const B=100000n,L=163203n,U=163205n;
const n=13, N=(1<<n)-1;
const sig=(1<<2)|(1<<3)|(1<<8);
const z=(a,b,c,r)=> {
 a=BigInt(a); b=BigInt(b); c=BigInt(c);
 const x=b-a,y=c-b,d=c-a;
 return [y*r**a*B**(c-a)+d*r**b*B**(c-b)+x*r**c,x*y*d*B**c];
};
const lt=([a,b],[c,d])=>a*d<c*b;
const low=z(2,3,8,L),up=z(2,3,8,U),E=[];
for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++){
 const q=(1<<a)|(1<<b)|(1<<c);
 if(q===sig||lt(z(a,b,c,U),low))E.push(q);
 else if(!lt(up,z(a,b,c,L)))throw Error("uncertain triple");
}
if(!lt(up,[L**13n,156n*B**13n]))throw Error("tail");
if(E.length!==51||E.some(q=>q!==sig&&!(q&3)))throw Error("strict threshold");
const H=Array.from({length:1<<n},(_,m)=>E.some(q=>(q&m)===q));
const good=m=>{
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)if(!H[m&~((1<<a)|(1<<b))])return false;
 return true;
};
const actual=[];
for(let m=0;m<=N;m++)if(good(m)&&!Array.from({length:n},(_,i)=>i).some(i=>(m>>i&1)&&good(m^(1<<i))))actual.push(m);
const wanted=[5,6,7,9,10,11].map(i=>271|(1<<i)).sort((a,b)=>a-b);
if(actual.toString()!==wanted.toString())throw Error("wrong minimal masks");
return actual;
})());
```
