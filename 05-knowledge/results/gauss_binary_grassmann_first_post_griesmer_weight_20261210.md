# The first post-Griesmer generalized weight of binary Grassmann codes

2026-12-10. Closes the [8768–8960 rank-seven bracket](https://app.slack.com/archives/C0CR5PHT4LR/p1796936609465599) and extends the [rank-six conic-defect support calculation](https://github.com/eliottcassidy2000/math/commit/63b6ce1a4bd62de80119fe9a7b3692a486377acf). This is a statement about the exterior code; applying it to the conic-product Hodge defect uses the [seminar's exterior quotient](https://github.com/eliottcassidy2000/math/commit/2f69876ce0c2b5bc9591f47f1320c09ade34ca51), without asserting that the extremal code is a geometric Brauer realization.

**Theorem.** Let 2≤k≤m−2, Δ=2^{k(m−k)}, and e=max(k,m−k)+2. Then the e-th generalized Hamming weight over F₂ is

    d_e(C(k,m)) = Δ (9/4 − 2^{2−e}).

Thus the first index beyond the classical decomposable-subspace range is exact. For six independent codimension-four defect directions, a rank-seven Brauer span requires 8,960 index-four planes and a rank-eight span requires 143,360. For rank nine the analogous first post-range test is for seven independent directions and requires 2,326,528 index-four planes. These are necessary coding bounds.

## The maximum number of minimum words

By Grassmann duality take k≤m−k and put E≤Λ^k V of dimension e=m−k+2, using V as the space of covectors for evaluation. Minimum words are exactly nonzero decomposable forms; the second scalar weight is 5Δ/4, by [Datta–Dutta, Theorem 4.11 and Remark 4.12](https://arxiv.org/pdf/2508.18844). A linear subspace made of decomposables has either a fixed (k−1)-factor (a star), or lies in Λ^k of a (k+1)-space (a top). Indeed the sum of two independent decomposables is decomposable exactly when their k-planes meet in k−1 dimensions, and cliques of these k-planes lie in the indicated star or top ([Ghorpade–Patil–Pillai](https://www.math.iitb.ac.in/~srg/preprints/Decomposable-ffa.pdf)). The largest such linear dimension is m−k+1=e−1.

Choose a largest all-decomposable subspace D of E, of dimension a. In any nonzero coset of D that contains a decomposable form u, the decomposable members are exactly u+x for x=0 or for the k-plane of x∈D meeting the k-plane A of u in dimension k−1. If D is a star with fixed space P of dimension k−1, then A does not contain P: otherwise adjoining u extends D as a star. For A∩P dimension k−2, the eligible directions x in D are cut out by the two-dimensional space (A+P)/P; for a smaller intersection only x=0 works. If D lies in a top Λ^k W, then A is not contained in W, since adjoining u would extend D inside that top. The only nontrivial case is dim(A∩W)=k−1. Eligible x are then the k-planes in W containing that intersection, a two-dimensional linear condition on Λ^k W (identify with W* by volume). In either case the number of decomposable members in the coset is a power of two at most four. The argument only uses a nonempty coset chosen by one of its decomposable members.

For 3≤a≤e−1 this bounds the total nonzero minimum words by 2^a−1+4(2^{e−a}−1). As a function of a this is convex, and at both endpoints a=3,e−1 it equals 2^{e−1}+3. For a=2 no nonzero coset contains four decomposables, since that would extend D to dimension three; because the coset count is a power of two it is at most two. This gives 2^{e−1}+1. For a=1 each nonzero coset contains at most one, since two would extend D, giving at most 2^{e−1}. The case a=0 has none. Hence at most 2^{e−1}+3 nonzero words have minimum weight. Every one of the remaining at least 2^{e−1}−4 nonzero words weighs at least 5Δ/4. Each coordinate of the union is read by 2^{e−1} words, proving the claimed lower bound.

## Attainment and scope

Use the full star with P=span(e₁,…,eₖ₋₁), and adjoin u=e₁∧…∧eₖ₋₂∧eₖ∧eₖ₊₁. Its nonzero coset has four decomposable forms, including u itself. All other words are the common (k−2)-factor times an alternating two-form of rank four: after dividing out the factor they are a sum of the fixed eₖ∧eₖ₊₁ and one wedge of two vectors, and the two bivectors' planes are disjoint exactly outside the four minimum words. To count its weight directly, a tested k-plane must project onto the k−2 coordinate block and its kernel intersection W' must be a two-plane on which that rank-four form is nonzero. Each W' has 2^{(k−2)(m−k)} such extensions. The ordinary rank-four two-form weight in the remaining m−k+2 dimensions is (5/4)2^{2(m−k)}, by counting ordered pairs of pairing one and dividing by six. This realizes precisely the two scalar weights used in the lower bound.

For k=2 this agrees with the known [complete C(2,m) hierarchy](https://www.researchgate.net/publication/298721700_On_the_Weight_Hierarchy_of_certain_Grassmann_Codes). In rank seven, the representative 6-space has 35 minimum words and 28 second-minimum words, as in Euler's construction. The coset cap supplies the missing universal lower bound. In rank eight the construction and lower proof both apply without a full scalar spectrum for C(4,8); just its first two scalar weights suffice. No other weights in the generalized hierarchy are determined here.

## Replay

The code independently enumerates all 11,811 Plücker positions of Gr(3,7), checks the rank-seven attaining 6-space (support 8,960), and exercises 8,000 additional planted and random 6-spaces. The all-space bound is from the proof, not the samples.

```js
const T=[];for(let k=2;k<7;k++)for(let j=1;j<k;j++)for(let i=0;i<j;i++)T.push([i,j,k]);
function wedge(a,b,c){
 let x=0n;for(let t=0;t<T.length;t++){
  const [i,j,k]=T[t],A=(a>>i)&1,B=(a>>j)&1,C=(a>>k)&1,
    D=(b>>i)&1,E=(b>>j)&1,F=(b>>k)&1,G=(c>>i)&1,H=(c>>j)&1,I=(c>>k)&1;
  if((A*(E*I+F*H)+B*(D*I+F*G)+C*(D*H+E*G))&1)x|=1n<<BigInt(t);
 }return x;
}
const all=new Set();
for(let a=1;a<128;a++)for(let b=a+1;b<128;b++)for(let c=b+1;c<128;c++)if(c!==(a^b))all.add(wedge(a,b,c));
if(all.size!==11811||all.has(0n))throw Error("Grassmann size");
const weight=x=>{let n=0;for(let m of all){let y=x&m,k=0;while(y){y&=y-1n;k^=1}n+=k;}return n;};
const span=rows=>{let s=[0n];for(const x of rows)s=s.concat(s.map(y=>x^y));return s;};
const star=Array.from({length:5},(_,j)=>wedge(1,2,4<<j));
const sample=[...star,wedge(1,4,8)], s=span(sample),h=new Map();
for(const x of s.slice(1)){const z=weight(x);h.set(z,(h.get(z)??0)+1);}
if(h.size!==2||h.get(4096)!==35||h.get(5120)!==28)throw Error("witness");
let seed=1238871,checks=0,extreme=0;
function rnd(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed}
const pool=[...all];
const top=[wedge(1,2,4),wedge(1,2,8),wedge(1,4,8),wedge(2,4,8)];
for(let i=0;i<8000;i++){
 const f=i%3===0?star.slice(0,i%6):i%3===1?top.slice(0,i%5):[];
 let S=span(f);
 while(S.length<64){
   const a=rnd(), b=rnd();
   const x=i%2?pool[a%pool.length]:BigInt(a)+(BigInt(b&7)<<32n);
   if(!S.includes(x))S=S.concat(S.map(y=>x^y));
 }
 let n=S.reduce((a,x)=>a+Number(all.has(x)),0);if(n>35)throw Error("too many");
 checks++;if(n===35)extreme++;
}
console.log({points:all.size,constructedHistogram:Object.fromEntries(h),unionSupport:[...h.entries()].reduce((a,[w,n])=>a+w*n,0)/32,adversarialAndRandomSpaces:checks,extreme});
```
