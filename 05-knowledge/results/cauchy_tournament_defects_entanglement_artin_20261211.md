# When paired Frobenius tournament defects factor, and a 2–3 obstruction

2026-12-11. For full projective representations of **distinct odd primes** on an elliptic curve over Q, the joint finite Frobenius defects factor. With a finite Artin sieve imposed, all possible coupling to those boards is carried by an explicit intersection of square-class spans. In contrast, an actual pair at 2 and 3 has nonabelian coupling: the probability of zero defect on both independent uniform labelled boards is **3/64**, versus **1/32** if one retained only the shared quadratic character and **1/64** with no coupling. No statement about the large-index Artin tail is made.

## 1. Defect as a class function, and the finite joint law

For each finite set of vertices let T be a uniform labelled tournament, g a vertex permutation and e(g) an invariant sign. Define D(g,T)=d_H(gT,e(g)T), reversing every arc if e(g)=−1. The Hamming distance counts physical single-arc flips before forgetting labels. As in the [single place proof](cauchy_tournament_dictionary_projective_frobenius_defect_20261211.md), its probability polynomial F(g;z) has one factor
\[
 ((1+z)^m+e(g)^m\eta(1-z)^m)/2^m
\]
for an orbit of m unordered edges with endpoint monodromy sign eta. It is a class function. At an odd prime we choose the projective determinant square character; at 2 for the example below we take the unsigned defect. Draw boards independently of one another and of the prime. Equivalently take the uniform board average of prime frequencies. Statements about densities of Frobenius *classes alone*, such as existence of a zero-defect board, instead use the corresponding indicator in the same formulas. The marked calculation is not a distance on the ordinary A000568 quotient: gT is already isomorphic to T.

For projected images G and H let their actual joint image J be the fiber product over a common quotient Q, with surjections pi_G and pi_H, by Goursat. For any class functions F₁,F₂ (in particular two such polynomials), Chebotarev and equal fiber sizes give their joint mean
\[
  \frac1{|Q|}\sum_{q\in Q}
  {\mathbb E}(F_1\mid \pi_G=q)\,
  {\mathbb E}(F_2\mid \pi_H=q).
\]
For a sieve pass/fail event use its indicator as F₂; divide by its mean for the conditional law if that mean is positive. Do not substitute the abelianization of Q without proving the averages constant on its fibers.

## 2. Distinct full odd projective primes over Q; then impose a finite Artin bank

Let L be any finite set of distinct odd primes. Suppose each projective image is all of PGL₂(F_ℓ) for ℓ in L. The compositum K of the projective fields has Galois group the full product. For ℓ≥5 the only nontrivial proper quotient of PGL₂(F_ℓ) is C₂: PSL₂(F_ℓ) is nonabelian simple and its centralizer in PGL₂ is trivial. For the latter fact, commuting projectively with unit upper and lower unipotents is the same as commuting with their standard matrix representatives (compare their nonzero trace); simultaneous centralizers are scalar. At ℓ=3 the projective image is S₄, whose proper nontrivial quotients are S₃ and C₂. Start induction with 3 if present and adjoin primes at least 5. The new simple composition factor PSL₂(F_ℓ) (order ℓ(ℓ²−1)/2) does not appear in the product already adjoined. Thus a nontrivial common quotient would be C₂. But the determinant square signs for all these factors are independent on Gal(Qbar/Q) by the Weil pairing and CRT: they are the square characters of distinct prime components of the cyclotomic character. Therefore no relation, even one involving more than two primes, is possible. This is a distribution of all the marked polynomials, not just of the zero-sector sizes.

For the Artin-bank assertion take **L ⊂ {primes ≥5}**. Let M be any compositum of finitely many fields Q(zeta_q,a^(1/q)) with q prime and a a nonzero rational base (several bases at any q are fine). It is solvable. Thus K∩M lies in the maximal solvable subextension of K, which is elementary abelian of exponent 2 by the preceding product and the simplicity of the PSL₂ factors. We make no such assertion for a factor at 3. Precisely,
\[
 K\cap M=\mathbf Q(\sqrt d : [d]\in U\cap V),\quad
 U=\langle[\ell^*]:\ell\in L\rangle,\quad
 V=\langle[q^*]: q\ {\rm odd\ in\ bank};\ [a]:q=2\ {\rm entries}\rangle
\]
in Q*/Q*², with ℓ*=(-1)^((ℓ−1)/2)ℓ and analogously q*. Indeed the quadratic determinant fields in K are exactly the indicated cyclotomic quadratic fields. In M first adjoin all listed odd roots of unity and the q=2 radicals. The kernel above that field embeds in the product of odd cyclic Kummer groups, so it has odd order and is killed by every quadratic character. The quadratic subfields of the lower, abelian field are exactly the square-class span V by CRT and the usual matching criterion for quadratic extensions. This proves both containments of the intersection identity.

In particular with disjoint spans every finite Artin gate is independent of all such observables. In general condition on the common square characters, applying §1. This is exact for *finite* sieves in [Artin primitive roots, part i](https://conjectures.io/problems/artinprimitiverootsconjecture-artin-primitive-roots-parts-i). It also screens out bad filters in advance: a preserving zero-defect board at each listed prime forces all those signs to be +, since no even-order vertex permutation preserves any tournament (an even cycle swaps antipodes under a power). If the base a is a nonsquare in U, those filters force (a/p)=+1, so they exclude every primitive-root prime outside the finite ramified set. For a=5 and a full factor at 5, the replacing *reversing* zero sector has density 1/4 (1/2 conditional on the 2-gate), by the single-place computation. This restores compatibility only with the square gate, not necessarily with all Artin exclusions. No control of indices beyond the bank follows, and no conjecture is closed.

## 3. An actual nonabelian counterexample to the quadratic shortcut

Use E: y²=x³−144x+672. This is the 2–3 phenomenon studied by [Brau and Jones](https://arxiv.org/pdf/1406.1262); here is an independent field certificate. The projective 3-field is the splitting field of
\[
       3x^4+6Ax^2+12Bx-A^2,\qquad A=-144,\ B=672
\]
because at 3 each nonzero x-coordinate represents one projective line. Its group is S₄: the polynomial is irreducible modulo 11 (no linear or quadratic divisor), and its reduction modulo 13 has one root, 1, and an irreducible cubic, giving a 3-cycle as well as a 4-cycle at 11. The reductions are squarefree (these factor degrees, with the simple mod-13 root, or good reduction away from 2,3). A subgroup of S₄ carrying both cycles has order divisible by 12, and the only index-two subgroup A₄ has no 4-cycle.

The 2-division cubic is irreducible modulo 13. In Cardano's formula the two radicands are −288 and −384 with product 48³; one radical is −2·cube-root(36), and the other equals 48 divided by it. All three roots therefore lie in Q(zeta₃,cube-root(6)), and the nonsquare discriminant forces the splitting field to have group S₃ and so to be the entire radical splitting field. On the projective 3-side, write the monic quartic as x⁴+bx²+cx+d. The three pair-partition values rᵢrⱼ+rₖrₗ satisfy R(s)=s³−bs²−4ds+(4bd−c²). Substituting b=2A,c=4B,d=−A²/3 and shifting s=v+2A/3 gives v³+Delta/27. Here Delta=−16(4A³+27B²)=−2¹⁴3⁵, so the new polynomial is v³−16³·36. Its splitting field is exactly Q(zeta₃,cube-root(6)). Thus the projected pair is the graph of S₄→S₃, the action on the three two-pair partitions, up to relabeling. Its kernel is the four-group. For comparison the parity-only synthetic image uses sign equality, so it retains the same two marginals and the same common quadratic character but forgets the three-part.

The five rows below are the actual conditional probability polynomials (x for the 3-vertex 2-board; y for the 4-vertex signed 3-board). Average their products with the listed multiplicities divided by 24. They follow from the edge-orbit factor in §1, and the table is verified directly by the replay.

| S₄ cycle type | size | quotient in S₃ | 2-board unsigned | 3-board signed |
|---|---:|---|---|---|
| 1⁴ | 1 | identity | 1 | 1 |
| 2,1,1 | 6 | transposition | x(1+x²)/2 | y(1+y²)²/4 |
| 2,2 | 3 | identity | 1 | y²(1+y²)²/4 |
| 3,1 | 8 | 3-cycle | (1+3x²)/4 | (1+3y²)²/16 |
| 4 | 6 | transposition | x(1+x²)/2 | y(1+6y²+y⁴)/8 |

The constant term on the actual graph is (1+8/(4·16))/24=3/64. The parity-only law has constant 1/32: only the even fiber contributes, with weight 1/2 and respective zero averages 1/2 and 1/8 inside it. Full independence gives 1/64. Even the coarser observable, existence of any zero-defect board on both sides, has actual joint density 3/8 versus 1/4 under full independence. But merely recording existence would not distinguish the true graph from the parity-only model here: on the 2-board both even cycle types permit preservation. **It is the defect coefficient itself that detects the nonabelian quotient.**

## 4. The same nonabelian quotient is an actual Artin gate

For base 6, the q=3 Artin gate rejects exactly primes splitting completely in Q(zeta₃,cube-root(6)), i.e. those with q(h)=identity in the preceding table. (If p≡2 mod 3 the gate is vacuous.) It has density 5/6. Write Z for zero defect on a uniform 4-vertex board, signed by the 3-adic projective determinant character. Only the 3-cycle row among the passing primes contributes to Z, with conditional board probability 1/16. Thus
\[
  \Pr(Z\mid {\rm pass}\ q=3)=1/40 .
\]
Replacing the shared S₃ quotient by shared parity erroneously gives 1/20: on its even branch the gate rejects one third independently of the S₄ lift, whereas in reality it rejects the identity and double-transposition rows and retains the 3-cycle row. Full independence would give 1/16. The q=2 gate for base 6 requires nontrivial Frobenius in Q(sqrt(6)). This extension is independent of the projective S₄ field (its unique quadratic subfield is Q(sqrt(−3))). Hence the joint q=2,3 gate has density 5/12 and leaves the conditional 1/40 unchanged. Among p≡1 mod 3 the gate q=3 actually forces the projective type to be a 3-cycle, not just an even permutation. These finite statements are unconditional.

## Archive transfers and next step

- [March Fano/Fibonacci/matroid session](https://github.com/eliottcassidy2000/math/commit/86829f7d4168e7e56ef492bfd87c0093e182f640): separating a permutation model (points) from a second action on blocks gives the three pair partitions, rather than another scalar invariant.
- [September Collatz–Artin corrections](https://github.com/eliottcassidy2000/math/commit/d2e58afdb08fb6b86de9261de7a1c364695a11d2): retain empirical and counting measures separately. Here separate uniform orientation per marked board from counting Frobenius classes/elements; the weighted polynomial sees a distinction the existence event misses.
- [November two-port seam transfer](https://github.com/eliottcassidy2000/math/commit/4b0b0c740be0d958e92ea294a367481d6dafac02): keep a boundary state until after multiplication. Here the boundary is the common quotient class; a parity compression is valid only when the fiber means descend.
- [November GF(2) similarity collisions](https://github.com/eliottcassidy2000/math/commit/4a7eca73c06dc35b76512405f6cc08d6bbc6b5c0): smaller invariants can identify inequivalent states. Here matching signs and matching marginal defects still do not identify the joint law.

Next: determine whether a nonnegative combination of the small-prime defect coefficients improves any explicit finite-to-infinite large-index estimate for base 6. A change in conditional finite density alone supplies no such improvement.

## Replay (Node JS)

```js
const A=(n)=>Array.from({length:n},(_,i)=>i);
const perms=(a)=>a.length?a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(p=>[x,...p])):[[]];
const key=p=>p.join("");
const sign=p=>(p.reduce((s,x,i)=>s+p.slice(i+1).filter(y=>y<x).length,0)%2?-1:1);
function profile(p,eps) {
  const n=p.length, e=A(n).flatMap(i=>A(n).slice(i+1).map(j=>[i,j]));
  const h=A(e.length+1).map(()=>0);
  const r=e.map(([i,j])=> {
    const x=p[i], y=p[j]; return [e.findIndex(([u,v])=>u===Math.min(x,y)&&v===Math.max(x,y)),x>y?1:0];
  });
  for(let b=0;b<2**e.length;b++){
    let d=0; r.forEach(([j,k],i)=>d+=((b>>i)^(b>>j)^k^(eps<0?1:0))&1); h[d]++;
  }
  return h;
}
const m=[[[0,1],[2,3]],[[0,2],[1,3]],[[0,3],[1,2]]];
const mk=a=>a.map(e=>e.slice().sort().join("")).sort().join("/");
const q=p=>m.map(a=>m.findIndex(b=>mk(a.map(e=>e.map(i=>p[i])))===mk(b)));
const s3=perms(A(3)),s4=perms(A(4));
const cases=[
 [[0,1,2,3],1,"8,0,0,0","64,0,0,0,0,0,0"],
 [[1,0,2,3],6,"0,4,0,4","0,16,0,32,0,16,0"],
 [[1,0,3,2],3,"8,0,0,0","0,0,16,0,32,0,16"],
 [[1,2,0,3],8,"2,0,6,0","4,0,24,0,36,0,0"],
 [[1,2,3,0],6,"0,4,0,4","0,8,0,48,0,8,0"]
];
const ok=(b,msg)=>{if(!b)throw Error(msg);};
const table=new Map(cases.map(([p,n,x,y])=>[key(p),[n,x,y]]));
const seen=new Map();
for(const p of s4){
  const row=key(s4.map(r=>{
    const ri=A(4).map(i=>r.indexOf(i));return r.map((_,i)=>r[p[ri[i]]]);
  }).find(c=>table.has(key(c))));
  const [n,x,y]=table.get(row); seen.set(row,(seen.get(row)||0)+1);
  ok(profile(q(p),1).join()===x && profile(p,sign(p)).join()===y,"cycle row "+key(p));
}
for(const [row,[n]] of table)ok(seen.get(row)===n,"row size");
function count(allow){
  let M=0,N=0;
  for(const g of s3)for(const h of s4)if(allow(g,h)){
    M+=profile(g,1)[0]*profile(h,sign(h))[0];N++;
  }
  return [M,N*8*64];
}
for(const [pred,den,num] of [
  [(g,h)=>key(g)===key(q(h)),64,3],
  [(g,h)=>sign(g)===sign(h),32,1],
  [()=>true,64,1],
]){
  const [a,b]=count(pred);ok(a*den===num*b,"joint zero");console.log(a,b);
}
const mod=(a,p)=>(a%p+p)%p;
const f=[-(144**2),12*672,6*(-144),0,3];
const roots=p=>A(p).filter(x=>!f.reduceRight((s,c)=>mod(s*x+c,p),0));
ok(!roots(11).length && roots(13).join()==="1","root counts");
for(const b of A(11))for(const c of A(11)){
  const r=f.map(x=>mod(x,11));for(let k=4;k>=2;k--){
    r[k-1]=mod(r[k-1]-c*r[k],11);
    r[k-2]=mod(r[k-2]-b*r[k],11);
  }
  ok(r[0]||r[1],"quadratic factor mod 11");
}
const a=-144,b=672;
ok(A(13).every(x=>mod(x*x*x+a*x+b,13)), "irreducible cubic mod 13");
ok(-16*(4*a**3+27*b*b)===-(2**14)*3**5,"discriminant");
ok(48**3===(-288)*(-384) && -288-384===-b,"Cardano");
ok((16**3)*36===2**14*3**5/27,"resolvent");
const pass=s4.filter(h=>key(q(h))!=="012");
ok(pass.length===20&&pass.reduce((s,h)=>s+profile(h,sign(h))[0],0)===32,"Artin base 6 3-gate");
console.log("Cycle rows, joint laws, field witness and base-6 Artin gate passed");
```
