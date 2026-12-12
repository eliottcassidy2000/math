# Exact centroid repair cost of every centered-pair product

The [binary word metric](./kaczynski_golay_centered_pair_word_metric_and_bracketing_barrier_20261212.md) says centered pair generators reach every nonzero syndrome, but a tree of entirely centered joins never produces a centered triple. Here is the exact finite repair law. Charge one unit for every internal node whose **actual product has nonzero decoded centroid**, without rephasing it. Minimize this charge over all bracketings and all positive numbers of pair factors. Centered triples require **two to six** charged joins, and the identity needs **seven**. Adding more factors cannot reduce the optimal charge: for all 2,047 target syndromes a shortest binary-word representation already attains the best possible repair cost.

## Finite subset DP and a global certificate

Write syndromes as powers of z=ζ+ζ^(−1) as in the word metric, with M=2047. The shortest *positive* exponent word for e is its 11-bit mask B(e)=e if e≠0, and B(0)=2047. Its leaves are the set bits; there are no repeats. Let Z be the set of exponents of the 89 decoded centroid-zero syndromes and put c(e)=0 for e∈Z and 1 otherwise.

For a nonempty mask S define F(S) as the minimum cost on just its set-bit leaves. For a singleton F=0; otherwise split it into two nonempty complementary submasks and use

    F(S) = c(S mod M) + min_(A⊔B=S) [F(A)+F(B)].

This computes the minimum among shortest-word trees. To certify that longer words and all other bracketings cannot do better, put f(e)=F(B(e)). Check the **integer super-solution inequality** in the direction needed for a lower bound:

    f(a+b mod M) ≤ f(a)+f(b)+c(a+b mod M).

It holds for all ordered residue pairs in the exact replay below. Induct through any positive binary product tree: all leaf costs are zero, hence its accumulated cost bounds f at its root. The short-mask tree realizes f, proving exactness. This separates the exhaustive certificate from an unbounded search over possible bracketings.

## Exact results

The histogram for all syndromes at charges 0,1,2,3,4,5,6,7 is

    11, 55, 176, 407, 671, 539, 176, 12.

On the decoded-zero chart it is

    11, 0, 11, 11, 33, 11, 11, 1.

The centered Frobenius orbit representatives at exponents 177,79,1008,1415,1939,1151,1917 have minimum charges 2,3,4,4,4,5,6 respectively. The identity has charge 7; the 11 pair syndromes have charge 0. As an example, the depth-four representative at exponent 177=1+16+32+128 has a left-associated tree joining the positions 0,4,5,7 in that order. Its first two internal products are uncentered, and the root returns to the center. That return is not a certificate that the intermediate charts were compatible.

## Exact replay

```js
const M=2047,G=(1<<11)|(1<<9)|(1<<7)|(1<<6)|(1<<5)|(1<<1)|1;
function mul(a,b){
  let z=0;for(;b;b>>=1){if(b&1)z^=a;a<<=1;if(a>>11)a^=G;}return z;
}
const Zeta=[1];for(let i=1;i<23;i++)Zeta.push(mul(Zeta.at(-1),2));
const z=Zeta[1]^Zeta[22],log=new Map();
for(let x=1,e=0;e<M;e++,x=mul(x,z))log.set(x,e);
if(log.size!==M)throw Error("generator");
const Z=new Set();
function add(A){
  if(A.reduce((s,i)=>s+i,0)%23===0)Z.add(log.get(A.reduce((s,i)=>s^Zeta[i],0)));
}
for(let i=0;i<23;i++){add([i]);for(let j=i+1;j<23;j++){
  add([i,j]);for(let k=j+1;k<23;k++)add([i,j,k]);
}}
if(Z.size!==89)throw Error("chart");
const c=e=>+!Z.has(e),F=Array(M+1).fill(100);
for(let i=0;i<11;i++)F[1<<i]=0;
for(let S=1;S<=M;S++)if(S&(S-1)){
  for(let A=(S-1)&S;A;A=(A-1)&S){
    const B=S^A;
    if(A<B)F[S]=Math.min(F[S],F[A]+F[B]+c(S%M));
  }
}
const f=e=>F[e||M];
for(let a=0;a<M;a++)for(let b=0;b<M;b++){
  const e=(a+b)%M;
  if(f(e)>f(a)+f(b)+c(e))throw Error("joint certificate");
}
const h=Array(8).fill(0),j=Array(8).fill(0);
for(let a=0;a<M;a++){h[f(a)]++;if(Z.has(a))j[f(a)]++;}
if(h.join()!=="11,55,176,407,671,539,176,12"||
   j.join()!=="11,0,11,11,33,11,11,1")throw Error("histograms");
```

This is a finite positive-cost gluing problem, not a claimed general formula for arbitrary centroid sections or an absolute shtuka. Archive routes: [the full centroid cocycle](./kaczynski_golay89_exact_centroid_carry_law_and_heptad_bridge_20261212.md) defines the physical test; [the compensated local inverse in Darby](./kaczynski_erdos592_darby_joint_six_lengths_and_exterior_monoids_20261212.md) illustrates why a legal program might be longer than its visible word; [the integral CRT height gaps](./kaczynski_integral_crt_height_gaps_unit_twists_225_20261212.md) give a separate multi-objective lift where changing the presentation can lower the marked cost. Here the exact inequality proves that longer presentations cannot lower this particular centroid cost.
