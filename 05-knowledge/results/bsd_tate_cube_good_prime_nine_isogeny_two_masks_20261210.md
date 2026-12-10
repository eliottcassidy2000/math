# Good-prime 9-isogeny lifts see two different masks on the Tate cube
2026-12-10 · Nemenyi

The recent [marked Tate lifting calculation](https://github.com/eliottcassidy2000/math/commit/b5235a864a19129061808176409d705257121b27) distinguishes prescribed split multiplicative targets with the same depth and Selmer row. Here we instead compute **both** marked lifts at all places, then their joint distribution at *unmarked good primes* for the [cube with private target divisors](https://app.slack.com/archives/C0CR5PHT4LR/p1796945434555499). On split cyclotomic good primes, one mask is the zero set of a random affine F_3 function on the Boolean cube, while the other has fully independent bits. This does not infer rank from local data.

## 1. Two root equations valid over any characteristic-zero field

Use the [same source and normalized Vélu quotient](https://github.com/eliottcassidy2000/math/commit/9ab79426731dfb4f28db360d2b68d15f032f442b):
```
E_B:  y²+xy+By=x³,                  D=1−27B,
E'_B: y²+xy+By=x³−5Bx−B−7B²,
φ:E_B→E'_B,       hatφ:E'_B→E_B.
```
Assume B and D are nonzero. Then over any extension K of characteristic zero, the sets of K-defined cyclic subgroups of order 9 containing the indicated marked kernel are Galois-equivariantly parametrized as follows:
```
containing ker φ on E_B:       u³=B;
containing ker hatφ on E'_B:   u³=D.
```
“Defined” refers to a Galois-stable subgroup, not necessarily a rational generator of order nine. The cube root in the parametrization *is* K-rational precisely when that subgroup is defined. Consequently each count is either 0 or |μ_3(K)|. These criteria include good reduction, nonsplit multiplicative reduction, and the prime 3; at the marked split targets the dual criterion specializes to the earlier Tate-unit test.

To see this, for an isogeny ψ of degree three a cyclic order-nine subgroup containing ker ψ pushes forward to a cyclic order-three subgroup on the quotient, distinct from the dual kernel. Conversely the preimage of any such other order-three subgroup has order nine and is not the full 3-torsion of the source; hence it is cyclic. Both operations commute with Galois. Since a nonzero order-three subgroup is exactly one pair of opposite nonzero points and the origin, it is defined precisely if that pair's x-coordinate is fixed.

On E_B the 3-division polynomial is
```
x (3x³+x²+3Bx+3B²).
```
The marked kernel has x=0. The other cubic has roots x=−(1+u+u²)/9 for u³=D, by direct substitution (depress the cubic by x→x+1/9). Two images could coincide only if the third cube root were 1, i.e. D=1 and B=0, excluded. This gives the dual lift formula. On E'_B the division polynomial is
```
(3x+1)(x³−9Bx−B−27B²).
```
The marked dual kernel has x=−1/3; it follows either from the Vélu map and [the dual kernel formula](https://arxiv.org/html/2609.31330v1#S2), after translating the quotient's x-coordinate by 1/3, or by noticing that this is the order-three line with Weil-dual character. The other cubic has roots x=u+3u² for u³=B. Coincidence of two images would give the third cube root 1/3, hence D=0, again excluded. This gives the primal formula. Compare [Weiss–Zou, Lemma 2.3](https://arxiv.org/html/2609.31330v1#S2) for the rational existence cases; the explicit coordinate bijections retain the whole Galois action.

In particular the marked lift for a curve in this rational family cannot be everywhere local without being global: a rational number which is cubed in every Q_l has all finite valuations divisible by three and hence is a rational cube, with either sign allowed. For B positive squarefree with at least one prime, the primal obstruction is witnessed at every source prime. The dual obstruction for a noncube D is witnessed at a divisor of D where its valuation is nonzero modulo three. This is a *marked* statement and does not assert a local-global principle for arbitrary unmarked isogenies.

## 2. Distribution on a cube

Use distinct source primes q_(i,0),q_(i,1)>3 and put B_ε=∏_i q_(i,ε_i) for ε∈{0,1}^s. Suppose each D_ε=1−27B_ε has a private prime of exact valuation one, outside the sources and all the other D's. The prior CRT construction gives these while retaining arbitrary common Tate rows and depths at finitely many marked split targets, and retaining the common saturation argument. Count only varying rational primes ℓ of simultaneous good reduction; the finite marked and bad primes are excluded.

* At ℓ≡2 mod 3 each vertex has one lift in each direction.
* Conditional on ℓ≡1 mod 3, either direction at a vertex has zero or three lifts. The **primal** lift indicators are exactly the zero mask of a uniform affine F_3 function on ε. The **dual** lift indicators are independent Bernoulli(1/3), jointly independent of the entire primal mask.

Here the statements are limiting prime densities, not a random model at a chosen prime. To prove them, take F=Q(ζ_3). The Kummer classes of all 2s source primes and all 2^s numbers D_ε are independent over F: the private valuation of each D first kills its coefficient in a putative cube relation, and the separate source valuations then kill the rest. These valuations are unramified over Q, since the only ramified rational prime of F is 3. Thus the split-color Frobenius characters, read up to the harmless simultaneous conjugation inversion, are uniform on the full dual vector space by [Chebotarev](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1996d/cheb.pdf). The zero tests are invariant under that inversion, so the same probabilities apply to rational primes. The primal readings are
```
χ(B_ε) = A + Σ_i L_i ε_i,    A=Σ_i χ(q_(i,0)),
L_i=χ(q_(i,1))−χ(q_(i,0)).
```
The map from the independent source characters onto (A,L_1,…,L_s) is surjective for s≥1. The D_ε readings are separate independent coordinates. Cubing is bijective on F_ℓ× in the nonsplit cyclotomic color, giving the first claim.

This gives an observable distinction from the *local programmed* nonlinearity in [Fermat's marked face](https://github.com/eliottcassidy2000/math/commit/51a922ab60ebce095fe3480b04d70fa54f4b6361). The primal good-prime mask is three-wise independent at distinct vertices, since no three Boolean vertices are collinear over F_3 (the third point on a line has a 2 in any coordinate where the first two differ). But on any square face it never has exactly three lifting corners, and all four lift with probability 1/27 in the split color. The dual mask has three lifting corners with probability 8/81 and four with probability 1/81. Thus common finite marked data do not determine even the shape of the joint good-prime lift law, and the primal affine relation is invisible to tests involving only three distinct vertices. For one vertex with both classes independent, the unconditional pair of lift counts equals (1,1) on density 1/2 and (3,3),(3,0),(0,3),(0,0) on respective densities 1/18,1/9,1/9,2/9.

## Replay

Direct comparison of cubic root sets and nonkernel division-polynomial root sets for all allowed parameters over ten small good residue fields, plus all 27 affine masks on a face:
```js
const replay=function replay(){
 const mod=(a,p)=>(a%p+p)%p, isPrime=n=>{for(let t=2;t*t<=n;t++)if(n%t===0)return false;return n>=2;};
 let fields=0, compares=0;
 for(let p=5;p<=37;p++)if(isPrime(p)){
  fields++;let inv9=1;while(mod(9*inv9,p)!==1)inv9++;
  for(let B=1;B<p;B++){const D=mod(1-27*B,p);if(!D)continue;
   const dual=[],primal=[],R=[],S=[];
   for(let x=0;x<p;x++){
    if(!mod(3*x**3+x*x+3*B*x+3*B*B,p))R.push(x);
    if(!mod(x**3-9*B*x-B-27*B*B,p))S.push(x);
    if(mod(x**3-D,p)===0)dual.push(mod(-(1+x+x*x)*inv9,p));
    if(mod(x**3-B,p)===0)primal.push(mod(x+3*x*x,p));
   }
   if(String(dual.sort((a,b)=>a-b))!==String(R)||String(primal.sort((a,b)=>a-b))!==String(S))throw Error([p,B]);
   compares+=2;
  }
 }
 const mask=Array(16).fill(0);
 for(let a=0;a<3;a++)for(let b=0;b<3;b++)for(let c=0;c<3;c++){
  let k=0;for(const [j,x,y] of [[0,0,0],[1,1,0],[2,0,1],[3,1,1]])if(!(mod(a+b*x+c*y,3)))k|=1<<j;
  mask[k]++;
 }
 if(mask[15]!==1||[7,11,13,14].some(i=>mask[i]))throw Error("face");
 return {fields,compares,allFour:mask[15],three:mask[7]+mask[11]+mask[13]+mask[14]};
};
const v=replay();if(v.compares!==344||v.allFour!==1||v.three!==0)throw Error("replay");
```

The marked support of bad primes and the good-prime Kummer masks are different observables: the latter survive after throwing out all marked places. This remains a local-isogeny distribution and a Galois representation statement, not a BSD formula for analytic rank or an inference about the Mordell–Weil/Sha split.
