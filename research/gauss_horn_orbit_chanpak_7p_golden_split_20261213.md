# Eight states split into 24 at a Chan–Pak sevenfold target

This extends [Lagrange's optimal-eight relabeling theorem](https://github.com/eliottcassidy2000/math/commit/b7d86340f97f7462c21e2c2be9e7bdf8f086bb72) and the [five-label Alexander detector](https://github.com/eliottcassidy2000/math/commit/3b4730b9046ff6746c90d8ed4dc7ccb07a662b9f). Throughout, a moving board is relabeled by a nontrivial finite permutation image P of the horned exterior group, hence P is perfect. The orbit counts boards under this action, not all possible label permutations.

**Exact thresholds.** For every prime p≥11, a tournament with H=p has minimum moving-orbit size 60. A tournament with H=7p has minimum 24 if it admits a genuine order-seven automorphism, and minimum 60 otherwise. The global optimum eight is therefore unavailable at these prime and sevenfold-prime heights. A literal pair at p=827 attains 60 and 24, respectively.

## 1. Path counts constrain the possible board stabilizer

Any tournament automorphism acts freely on its ordered Hamilton paths. Its full automorphism group therefore has order dividing H. A permutation of prime order p has a p-cycle on some vertices, inducing a cyclic tournament on those p points. Every one of its (p−1)/2 forward steps gives a Hamilton cycle by repeated translation, and each starting point gives a distinct Hamilton path. Consequently its H is at least p(p−1)/2. A Hamilton path of an induced subtournament extends to a full path by successive single-vertex insertion, preserving its ordered subsequence, so H is monotone for induced subtournaments.

Thus a tournament with H=p, p≥5, has trivial automorphism group. For H=7p the same argument rules out an order-p automorphism for p≥17. For p=11,13 the replay exhausts the 32 and 64 possible step sets and verifies H>7p in both cases. Cauchy's theorem now gives Aut(T)=1 or C7 for every prime p≥11 in the sevenfold lane.

If the automorphism group is trivial, the orbit has |P| states. The smallest nontrivial finite perfect group has order 60, attained by A5. A tournament in either lane has at least five labels, so A5 acting on any five of them realizes the bound, since the horned exterior surjects onto A5 by its commutator presentation.

If Aut(T)=C7, its stabilizer in P is either trivial or C7. In the latter case |P| is divisible by seven and four: perfectness, Feit–Thompson and the sign of the regular action give the same divisibility-by-four argument as in the eight-state theorem. Below 168, orders divisible by 28 are 28,56,84,112,140. The two-prime orders are solvable by Burnside, and at 84 and 140 the Sylow seven subgroup is normal by Sylow's count, with solvable quotient (order 12 or 20). So [P:C7]≥168/7=24. To attain equality, put every seven-cycle of the automorphism in a common Singer coordinate, let GL(3,2) act diagonally on their seven nonzero vectors, and fix all remaining labels. The subgroup C7 is in this action and is exactly the stabilizer. Lagrange's commutator replay gives a surjection of the horn group onto GL(3,2), hence this is a legitimate monodromy.

Writing G=GL(3,2), the natural map G/C7→G/(C7⋊C3) exhibits the exact three-to-one relation: the 24-state carrier remembers the phase lost by the eight-state carrier. That missing multiplier of order three cannot stabilize a 7p board with p≥11, because it would force 21|H. On a seven-point module this distinction is literal: the Paley steps {1,2,4} give eight states and 189 paths; carousel steps {1,2,3} give 24 states and 175 paths. The replay checks the two GL orbits. The Paley number 189 counts 27 paths per translating orbit, but the eight-state stabilizer has order 21 and reads nine path orbits instead.

For p=827 the lower board has outgoing row masks `398,392,410,144,323,31,431,48,168`; the upper uses a seven-carousel, a transitive two-chain and a singleton in cyclic order, and has 5789 paths. The old [paired-root induction](https://github.com/eliottcassidy2000/math/commit/0e4bf46f13224927b67d8bd4a06b04bfadf92f09) and [genuine rotational bank](https://github.com/eliottcassidy2000/math/commit/0a48ebc1e8825e7a0b0cd9b87808ecfeca8b9fde) separate the task of finding more targets from the orbit optimization. If a single common relabeling carries both members of a pair on an equal-sized label set (add neutral ordinal vertices if necessary), attaining the upper minimum 24 forces |P|=168; the lower, rigid member then has 168 states under this same action. Optimizing two separate actions is a different problem.

**What remains for Chan–Pak.** The [attainment conjecture](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17) reduces to realizing p and 7p for all primes p≥11. Ordinal sums multiply path counts. The replay gives literal masks for 35,49,63,343; 3,5 are trivial small seeds. Exponents of seven at least two use 49 and 343. A single seven either pairs with a prime ≥5 (use 35 for 5) or, in 7·3^a with a≥2, uses 63. The excluded values 7 and 21 are not covered. The orbit theorem does not assert that all p and 7p occur, nor that all sevenfold targets have a rotation.

## 2. The exact golden obstruction is a commutator, not degree five

The archived [golden Dickson quintics](https://github.com/eliottcassidy2000/math/commit/69fa13d48790a5aab607075e98043ef0e118b217) D5(X)−3 and D5(X)−7 are radical-solvable with root group F20=C5⋊C4. The second derived group is trivial, while the first is C5. Thus a nontrivial translation can be a one-layer horn read, but **every** two-layer commutator read is trivial in F20. Indeed if m is multiplication by 2 on F5 and a is translation by 1, [m,a]=a, but translations commute. In the archived [one-coefficient S5 neighbor](https://github.com/eliottcassidy2000/math/commit/a7b958eda7d8f115836d6ee7ebc85d356eae383d), the derived subgroup is A5, which is perfect; the explicit recursive A5 rules show five root labels can carry the horn read at arbitrarily many layers. Every S5 image of the horn group has trivial sign and so lies in A5. The two different quintic behaviors come from the derived group, not simply from the number of sheets or the presence of the golden ratio.

### A rational integral mark that reads the two golden phases

Let V be the rational sum-zero space on the five root labels, in basis e_i−e_5, so the Gram matrix is I+all-ones and its determinant is 5. On Λ²V define the rational operation J by `u wedge Jv = <u,v> epsilon`, with epsilon the volume from this basis and the inner product induced from V. It is sqrt(5) times the Euclidean Hodge star. In the wedge basis its matrix is the exterior Gram matrix multiplied on the left by the signed complement pairing. Hence J is integral, J²=5, and an even permutation preserves J while an odd permutation negates it.

The two eigenspaces split Λ²V over Q(sqrt(5)). For a five-cycle g, its eigenvalues on V are ζ,ζ²,ζ³,ζ⁴, and on Λ²V they are 1,1,ζ,ζ²,ζ³,ζ⁴. Each real eigenspace of J has dimension three and gets one conjugate pair and one eigenvalue 1: the multiplicity of eigenvalue 1 is even, so each odd-dimensional real summand needs one. Thus their traces are φ and 1−φ, exchanged by g→g² or an odd relabeling. The rational six-dimensional trace cannot distinguish those two classes; neither can the rational root cycle profile even at all powers. But the signed marked integer
```
(1/5) tr(J · Λ²g)
```
is +1 on one five-cycle class, −1 on the other, and 0 elsewhere in S5. The exact replay checks all 120 permutations, including 12 of each sign. This is a faithful distinction **of the two golden five-cycle phases**, not a claim that a single trace determines every Galois class. It also explains why a nontrivial rational faithful action of A5 needs at least four dimensions: a nontrivial element of order five already needs the full rational cyclotomic degree four. The sum-zero root action attains four, but the golden three-dimensional summands require an irrational coefficient field.

The structure survives under a marked quadratic-volume choice; an odd label change swaps the two phases. Thus the horned 4-to-5 threshold, the 8-to-24 orbit threshold and the radical-solvability change all test different pieces of information. No GRH or Chan–Pak completion follows by equating their numbers.

## Replay

```js
"use strict";
function A(x){if(!x)throw Error("assert")}
function h(T){const n=T.length,F=new Float64Array((1<<n)*n);
 for(let j=0;j<n;j++)F[(1<<j)*n+j]=1;
 for(let s=1;s<(1<<n);s++)for(let j=0;j<n;j++)if(s>>j&1){
  const v=F[s*n+j];if(!v)continue;let r=T[j]&~s;
  for(;r;r&=r-1){const b=r&(-r),i=31-Math.clz32(b);F[(s|b)*n+i]+=v}
 }return F.slice(((1<<n)-1)*n).reduce((s,x)=>s+x,0)}
function C(p,s){const a=[];for(let i=1;i<=p/2;i++)a.push(s>>(i-1)&1?i:p-i);return Array.from({length:p},(_,i)=>a.reduce((m,k)=>m|1<<((i+k)%p),0))}
const minima={};
for(const p of [5,7,11,13]){
 let best=Infinity,bestmask=[];
 for(let j=0;j<1<<((p-1)/2);j++){const a=h(C(p,j));if(a<best){best=a;bestmask=[j]}else if(a===best)bestmask.push(j)}
 minima[p]=[best,bestmask];
}
A(minima[11][0]>77&&minima[13][0]>91);

const W={35:[2,12,1,101,15,87,23],49:[72,93,81,20,1,31,56],63:[110,8,10,112,231,70,6,111],343:[218,216,43,64,76,27,164,60]};
for(const [k,t] of Object.entries(W)){
 for(let i=0;i<t.length;i++)for(let j=0;j<t.length;j++)if(i===j)A(!(t[i]>>j&1));else A(((t[i]>>j)^(t[j]>>i))&1);
 A(h(t)===Number(k));
}
const pairs=n=>Array.from({length:n},(_,i)=>Array.from({length:n-i-1},(_,j)=>[i,i+j+1])).flat();
const perms=L=>L.length?L.flatMap((x,i)=>perms(L.filter((_,j)=>j!==i)).map(w=>[x,...w])):[[]];
const mul=(A,B)=>A.map(r=>B[0].map((_,j)=>r.reduce((s,x,i)=>s+x*B[i][j],0)));
const tr=M=>M.reduce((s,r,i)=>s+r[i],0);
const eq=(A,B)=>A.flat().join()===B.flat().join();
const wedge=M=>pairs(4).map(([a,b])=>pairs(4).map(([i,j])=>M[a][i]*M[b][j]-M[a][j]*M[b][i]));
const G=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>+(i===j)+1));
const W2=pairs(4).map(x=>pairs(4).map(y=>new Set([...x,...y]).size===4?(-1)**[...x,...y].reduce((s,a,i)=>s+[...x,...y].slice(i+1).filter(b=>b<a).length,0):0));
const J=mul(W2,wedge(G));A(eq(mul(J,J),J.map((r,i)=>r.map((_,j)=>5*+(i===j)))));
const hist={};
for(const g of perms([0,1,2,3,4])){
 const sign=(-1)**pairs(5).filter(([i,j])=>g[i]>g[j]).length;
 const M=G.map((r,i)=>r.map((_,j)=>+(g[j]===i)-+(g[4]===i))),L=wedge(M);
 A(eq(mul(L,J),mul(J,L).map(r=>r.map(y=>sign*y))));
 const z=tr(mul(J,L))/5;hist[z]=(hist[z]??0)+1;
}
A(hist[-1]===12&&hist[0]===96&&hist[1]===12);
function m8(a,b){let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&8)a^=11}return z}
const f=[1];for(let i=1;i<7;i++)f.push(m8(f.at(-1),2));const F=[];
for(let a=1;a<8;a++)for(let b=1;b<8;b++)for(let c=1;c<8;c++){
 const L=f.map(x=>((x&1)?a:0)^((x&2)?b:0)^((x&4)?c:0));if(!L.includes(0)&&new Set(L).size===7)F.push(L.map(x=>f.indexOf(x)))
}
function orb(S){return new Set(F.map(p=>pairs(7).map(([i,j])=>+S.includes((p[j]-p[i]+7)%7)).join(""))).size}
A(F.length===168&&orb([1,2,4])===8&&orb([1,2,3])===24);
console.log({minima,W,markedTrace:hist,Paley:orb([1,2,4]),carousel:orb([1,2,3])});
const U=[398,412,440,496,481,451,391,768,512,127],L=[398,392,410,144,323,31,431,48,168],n=827;
for(let j=2;j*j<=n;j++)A(n%j!==0);
A(h(L)===n&&h(U)===7*n);
const rot=Array.from({length:10},(_,i)=>i<7?(i+1)%7:i);
for(let i=0;i<10;i++)for(let j=0;j<10;j++)A((U[i]>>j&1)===(U[rot[i]]>>rot[j]&1));
console.log({paired:[h(L),h(U)],rotation:true});
```
