# A finite residue test for the Habiro denominator route

2026-12-11. The diagonal idempotent and the inverse-limit exhaustion give a sharper **joint** test: a nonunit scalar in the Tate pairing ideal can suffice even with nondense integral restrictions. The residue condition only tests that scalar, not vanishing of the entire lim¹ tower on its own. It also has a sharp failure mode: residue images can even be surjective while the denominator has a nontrivial torsion kernel.

## 1. The exact chart test

Retain the notation of Fermat's [diagonal denominator result](fermat_habiro_artin_diagonal_denominator_ideals_20261211.md). Fix a deck weight j, suppose the base H¹(1) is zero, and choose a scalar a in I_j (no need to lie in the intersection J when only weight j matters). Then a kills H¹(L^j). Suppose a countable inverse chart computes the actual analytic cover as in [Parmenides's exhaustion test](https://app.slack.com/archives/C0CR5PHT4LR/p1796959519301869), and let M_n be the weight-j groups in degree zero of its scalar spectra. Assume:
1. multiplication by a is injective on each M_n, after replacing the chart by a cofinal subsequence if needed;
2. the inverse limit of weight-j degree-one groups has no a-torsion (for example, they all vanish).

Set Q_n=M_n/aM_n. The countable derived inverse-limit exact sequence for
\[
 0\longrightarrow M_n\xrightarrow{a}M_n\longrightarrow Q_n\longrightarrow0
\]
gives
\[
 (\lim{}^1M_n)[a]\ \cong\ 
       \operatorname{coker}\!\left(\lim M_n\longrightarrow\lim Q_n\right).
\]
The next term also identifies (\lim^1 M_n)/a with lim¹Q_n, because lim² of a countable tower is zero. These assertions follow directly by the two-term product complex f((x_n))=(x_n-r_n x_{n+1}); apply the snake lemma to its two degreewise short exact rows (products preserve surjectivity). Taking limits commutes with the tame deck-weight projector, an actual splitting, so no argument with the ungraded total can replace this step.

The Milnor sequence for the actual cover injects the weight-j lim¹ M_n into H¹(L^j) and has quotient the limit of weight-j local degree-one groups. Because a annihilates the middle term and acts injectively on the quotient by assumption 2, that quotient vanishes. Thus H¹(L^j) is exactly lim¹ M_n and is entirely a-torsion. **Under these hypotheses it is exactly the displayed cokernel.** In particular:
- If the modulo-a tower is pro-zero (for each n some composite later restriction maps M_m to aM_n), then lim Q_n=lim¹ Q_n=0, a is invertible on lim¹ M_n, and the single denominator forces vanishing.
- More generally it is enough for every compatible modulo-a sequence to lift to a compatible integral sequence.
- Merely having finite residue groups, stabilized images, or even surjective residue restrictions is **not** enough. Mittag–Leffler of Q_n gives a-divisibility of lim¹ M_n, not a-torsion-freeness.

A complementary route no longer requires injectivity assumptions. In [Fermat's closed-image decomposition](fermat_habiro_weight_exhaustion_closed_image_criterion_20261211.md), let C_n be the compatible dense submodule and let K be the ideal of scalars b for which eventually b r_(n,m)(M_m) lies in C_n for every n. Such scalars annihilate lim¹ M_n. If the local degree-one limit is zero, the weight-j obstruction is therefore annihilated by I_j+K. In particular **comaximality of the two ideals suffices**, even if both are proper and the individual scalars are zero divisors on some chart groups. This is independent of the modulo-a lifting route above and localizes any remaining obstruction to the overlap of the two closed supports.

This is a conditional criterion for the [realized Habiro cover](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=116), not a claim about its actual charts. For the real target one must still exhibit a usable a∈I_j and verify the chart and residue hypotheses.

## 2. A finite-state stationary special case and sharp models

Suppose M_n=M, the transition is a fixed injective operator T, and M/aM is finite or finite-dimensional over a field. Let W=∩_{n≥0} T^nM and let U be the eventual image of powers of the induced operator \bar T on M/aM. Then
\[
 (\lim{}^1(M,T))[a]\simeq U/\operatorname{im}(W\longrightarrow M/aM).
\]
Indeed evaluation in coordinate zero identifies lim M with W by uniqueness of preimages under T, and lim Q with U because \bar T is an automorphism on its stable image. Thus one computes U by finite iteration but must separately identify which of its states have integral lifts. The dimension of U alone is not the obstruction.

For M=Z² and T(x,y)=(3y,x), W=0 since T²=3I. For a=3 the stable residue image is zero and a acts invertibly on lim¹. For a=2, the stable image is all of (Z/2)² and the 2-torsion is exactly that group. For T=diag(1,3) and a=3, the stable residue image is instead one-dimensional, but it all lifts through W=Z⊕0, so there is no 3-torsion. These cases distinguish pro-zero, persistent but liftable, and persistent but obstructing.

In the square-zero chart model with M=k[t], T=t, W=0, this also calculates the full kernel for every nonzero polynomial a:
\[
  (k[[t]]/k[t])[a]\simeq k[t]/(g),\qquad
  a=t^r g,\quad g(0)\ne0 .
\]
Here lim¹≅k[[t]]/k[t] by summing t^n b_n. The stable residue image is the g factor of k[t]/(t^r g) by CRT: the t-adic factor is eventually killed and multiplication by t is invertible on the g factor. Alternatively the torsion classes are represented by h/g with h taken modulo g. In particular t acts invertibly on this nonzero lim¹, while t−1 has nonzero torsion represented by 1/(1−t). Choosing the wrong nonunit in a hypothetical denominator test can therefore change the conclusion completely. The model is not assumed to have t in a genuine geometric pairing ideal.

## 3. Dictionary transfer and three archive experiments

- [June relation versus object](https://github.com/eliottcassidy2000/math/commit/608ce5eae55951e92f081d4a0f51f7a4344e1334): the transition, not the number of states, is the input. Here replace a scalar residue count by its actual stable image under the marked restriction.
- [July scoped Hensel lifting](https://github.com/eliottcassidy2000/math/commit/0b53f49fccd6f18f39e0d7621eb65cffb8321708): a correct finite residue or transitivity statement is not the same as an integral lifting assertion. Here the quotient by W is the exact lost datum.
- [August Rule 30 all-period Smith law](https://github.com/eliottcassidy2000/math/commit/f044e266f0b1cd2ad33211fd812f144394d348fe) and [October ternary joint saturation](https://github.com/eliottcassidy2000/math/commit/8a2128ddc0b57e8046ce3d837f042620262b5b62): use exact marked lattice images before counting compatible addresses, and keep the joint congruence separate from visible marginal states.

The same distinction occurs in the tournament metagraph: a coherent marked orbit trace need not lift to compatible representatives. Here the exact structure is a tower of **abelian** marked residue modules, and the observable is its cokernel; an ordinary A000568 vertex count cannot represent it. Hadamard's one-arc ternary reconstruction concerns an actual finite, marked projective lift. It does not supply any of the analytic restriction maps in §1. The concrete next computation for genuine Habiro is the weight-one residue system after choosing a candidate denominator: is it pro-zero, or can its stable residue states be lifted by actual weight-one sections? No claim about Tate or Hilbert 12 existence follows from the formal test.

## Replay of the finite residue examples (Node JS)

```js
const assert=(b,s)=>{if(!b)throw Error(s)};
const mod=(a,p)=>(a%p+p)%p;
function stable(T,p){
 let set=Array.from({length:p*p},(_,i)=>i),depth=0;
 for(;;){
  const next=[...new Set(set.map(i=>{
    const x=i%p,y=Math.floor(i/p);
    return mod(T[0][0]*x+T[0][1]*y,p)+p*mod(T[1][0]*x+T[1][1]*y,p);
  }))].sort((a,b)=>a-b);
  if(next.join()===set.join())return {size:next.length,depth};
  set=next;depth++;
 }
}
const T=[[0,3],[1,0]], U=[[1,0],[0,3]];
assert(stable(T,3).size===1&&stable(T,3).depth===2,"3-pro-zero");
assert(stable(T,2).size===4&&stable(T,2).depth===0,"stable invertible mod 2");
assert(stable(U,3).size===3,"persistent integrally liftable coordinate");
for(const p of [2,3,5,7,11])console.log(p,stable(T,p),stable(U,p));
```
