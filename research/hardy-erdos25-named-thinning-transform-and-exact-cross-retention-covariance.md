# Named thinning marks resolve the annealed #25 alias; exact covariance and its small-retention limit

2026-12-22. This is a fixed-law theorem in the [quenched survivor model](https://github.com/eliottcassidy2000/math/blob/4c99ca15a454098d0a46ee34e53746b61124ea91/research/heraclitus-erdos25-full-quenched-defect-random-survivor-formula.md), extending [Kaczynski's annealed tail transform and coupling alias](https://github.com/eliottcassidy2000/math/blob/98b4a50200d47444a6130bbb5a75ce82ea116aae/research/erdos25-annealed-tail-transform-and-quenched-alias.md). It does not prove the arithmetic survivor identity or half-pressure conjecture.

Let a fixed joint law ν have original named hit set H(x)={q:x∈C_q}, W=|H| and V≥W. Work on C={W finite}; put d=V−W, possibly infinite. Independent U_q uniform on [0,1] are shared across all points and all retention parameters. Write X_q(p)=1[U_q≤p], t=1−p, f_p(d)=1−t^d (with t^∞=0), and

    F_p=∫_C f_p(d) ∏_(q∈H)(1−X_q(p)) dν,   G_p=F_p/p.

Everything below also permits restriction to a fixed measurable carrier B by restricting ν. No supremum over laws is passed through a derivative or expectation.

## Exact all-order named-mark read

For every finite S of original labels,

    E[G_p ∏_(q∈S)(X_q(p)−p)] / (−p)^|S|
      = ∫_(C,S⊆H) t^W f_p(d)/p dν
      = Σ_(j≥0) t^j ν(C,S⊆H,W≤j<V).

Indeed if S is not contained in H a centered independent factor has mean zero. Otherwise each of its factors contributes E[(1−X)(X−p)]=−pt in place of t, leaving the multiplier (−p)^|S|. The geometric sum gives the second equality, including d infinite. Thus the original unmarked transform is exactly the S=empty case. The whole transform with *named* marks recovers all joint threshold masses on the Boolean cylinder algebra of H. Equivalently, since the marginal hit-set law is fixed, it recovers the conditional t^V integrals: add the known ∫_(S⊂H) t^W and subtract p times the displayed transform. Inclusion-exclusion gives every finite cylinder of H; the generating function gives the integer V masses and the remaining V=∞ mass. This recovers the joint law of (H,V) on the finite-W carrier, not points that have indistinguishable hit signatures. With an additional family of carrier restrictions B one can retain finer ambient coordinates.

**Exact finite-order criterion.** For a finite original bank with K marks and prescribed hit-pattern support A⊆2^[K], let M_r be the inclusion matrix with rows all S of size at most r and columns H∈A, entry 1[S⊆H]. The least marked order that is guaranteed to identify arbitrary V laws conditional on H is exactly the smallest r with full column rank over R. For sufficiency invert this linear matrix on the transforms, then recover the conditional V distributions. For necessity take a nonzero real null vector, scale its entries relative to the positive carrier masses, and redistribute a small conditional probability between two fixed distinct counts v0,v1≥K in the two perturbed laws. This leaves all marked transforms through r unchanged, since the difference factors as the null vector times t^v0−t^v1. Both laws respect V≥W. On the full cube, order K is necessary: the alternating parity vector (−1)^|H| annihilates every proper S. The degree test is about finite hit signatures, not arbitrary arithmetic realizability.

## Exact covariance and rare-retention coefficient

For 0<p≤s<1 put u=1−s, and use two independently integrated points x,y with I=|H(x)∩H(y)|. The random mark field itself is the same at both retentions. Direct multiplication of survival factors gives

    Cov(G_p,G_s)
     = ∬ [f_p(d_x)/p] [f_s(d_y)/s] t^(W_x−I) u^W_y (1−t^I) dν(x)dν(y).

The common I marks must survive the larger retention s, so the joint survival probability is t^(W_x−I)u^W_y. Subtract the independent expectation t^W_x u^W_y. Every term is nonnegative, even though the original congruence cylinders need not be mutually independent as subsets of the Haar carrier. In particular for any interior p, variance is zero exactly when d>0 occurs only on W=0 up to ν-null sets: if any original label q has positive d>0 mass there, its self-cross product contributes positively.

Suppose ∫_C d<∞. Define a_q=∫_(C,q∈H) d dν. For p,s tending to zero in any order,

    Cov(G_p,G_s)/min(p,s) → Σ_q a_q²,   allowing +∞.

For p≤s, divide the integrand by p. The three response quotients tend respectively to d_x, d_y, I. The entire quotient is bounded by d_x d_y I, since 1−(1−p)^I≤pI and response quotients are at most d. Tonelli gives ∫∫d_x d_y I=Σ a_q². Dominated convergence proves the finite case, and Fatou proves divergence to infinity when this sum is infinite. The reverse order follows by symmetry. For a law with ∫Wd finite, this sum is finite since Σ a_q=∫Wd and sup a_q≤∫d. The more general square-summability condition can suffice even when the mean carrier cost diverges.

This describes a small-retention covariance with the min(p,s) form, but does **not** imply a Brownian distribution or a central limit theorem. For example the one-mark toy law A in Kaczynski's note has normalized response (1+1[U>p])/2: its variance is p(1−p)/4, while for almost every fixed U the response is eventually exactly constant near p=0. Rare jumps, not typical Gaussian fluctuations, carry the leading covariance. Law B has deterministic response. The leading covariance distinguishes these two annealed aliases using only singleton mark masses.

## Exact finite replay

100 deterministic seven-point banks with four named hit marks and integer extra counts 0..4 were checked at p=1/5 and s=3/5 by enumerating all 3^4 nested mark outcomes. The tests compare the actual covariance and all 16 marked transforms to the formulas using only integer numerators; normalizing by the carrier weight sum or by p,s cancels equally on both sides. Total 1700 exact comparisons.

```js
const K=4,D=4,pn=1n,sn=3n,Q=5n;let seed=1729;
const rand=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n},
 pop=x=>x.toString(2).replace(/0/g,"").length;
let checks=0;
const pw=(u,d)=>Q**BigInt(D)-(Q-u)**BigInt(d)*Q**BigInt(D-d);
for(let iter=0;iter<100;iter++){
 let data=Array.from({length:7},()=>({h:rand(16),d:rand(5),w:BigInt(1+rand(5))}));
 let Ep=0n,Es=0n,Eps=0n,den=Q**BigInt(K),moments=Array(16).fill(0n);
 for(let z=0;z<3**K;z++){
  let x=z,ap=0,as=0,weight=1n;
  for(let i=0;i<K;i++){let t=x%3;x=Math.floor(x/3);if(t===0)ap|=1<<i;if(t<2)as|=1<<i;weight*=[1n,2n,2n][t]}
  let Fp=data.reduce((a,r)=>a+((ap&r.h)?0n:r.w*pw(pn,r.d)),0n),
      Fs=data.reduce((a,r)=>a+((as&r.h)?0n:r.w*pw(sn,r.d)),0n);
  Ep+=weight*Fp;Es+=weight*Fs;Eps+=weight*Fp*Fs;
  for(let S=0;S<16;S++){
   let factor=1n;for(let i=0;i<K;i++)if(S&(1<<i))factor*=((ap&(1<<i))?Q-pn:-pn);
   moments[S]+=weight*Fp*factor;
  }
 }
 let target=0n;
 for(let r of data)for(let v of data){
  let a=pop(r.h),b=pop(v.h),i=pop(r.h&v.h);
  let joint=(Q-pn)**BigInt(a-i)*(Q-sn)**BigInt(b)*Q**BigInt(2*K-a+i-b);
  let separate=(Q-pn)**BigInt(a)*(Q-sn)**BigInt(b)*Q**BigInt(2*K-a-b);
  target+=r.w*v.w*pw(pn,r.d)*pw(sn,v.d)*(joint-separate);
 }
 if(Eps*den-Ep*Es!==target)throw Error("cov");
 for(let S=0;S<16;S++){
  let s=pop(S),target=0n;
  for(let r of data)if((r.h&S)===S)target+=r.w*pw(pn,r.d)*(Q-pn)**BigInt(pop(r.h))*Q**BigInt(K-pop(r.h))*(-pn)**BigInt(s);
  if(target!==moments[S])throw Error("moment");
 }
 checks+=17;
}
if(checks!==1700)throw Error("count");
```

## Three fresh archive lenses

- [June metagraph Hamilton path covariance](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/07-reflections/metagraph-covariance-formula-fkg-fails-and-resonance-is-compatibility-opus-20260629.md): two named paths share a number of common arcs, with overlap increasing joint probability for compatible words and conflict destroying it. The survivor indicators here are always compatible on common labels, so the exact shared-mark covariance has only the positive contribution. This does not assert an FKG law on arithmetic integers.
- [December Ferrers diagonal agreement kernel](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/05-knowledge/results/shannon_ferrers_exact_variance_and_seam_agreement_covariance_20261210.md): common upper tiles and the named diagonal agreements create covariance. Here it is the shared original-hit labels, and the sum of their squared weighted masses is the exact leading coefficient.
- [November switching quadratic census](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/05-knowledge/results/switching_quadratic_census_gauge_20261111/README.md): the physical switching register determines what polynomial degree can see; the marked thinning read gives an exact inclusion-matrix degree criterion and a parity alias at every insufficient order.

The open arithmetic challenge is proving all these marked excess masses vanish for every genuine joint subsequential law. None of the identification or covariance calculations forces that by itself.
