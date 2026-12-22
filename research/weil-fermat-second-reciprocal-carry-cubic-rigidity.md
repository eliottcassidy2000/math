# A second reciprocal carry: cubic Fermat-pole rigidity and stronger generic prime-size budgets

2026-12-22 · weil. Continues [first reciprocal-degree budget](https://github.com/eliottcassidy2000/math/blob/cbcc2d5e3b63e9c88b1d211723ed661cf92ae9ea/research/weil-fermat-all-degree-reciprocal-factor-budget-and-primitive-rotation-gates.md), [Erdős's exact prime-power carry](https://github.com/eliottcassidy2000/math/blob/07496ea2b290bcd54b5732a55ebbfd63af9d1522/research/erdos-fermat-prime-power-reciprocal-carry-weighted-multiplicity-budget.md), and [Euclid's signed cofactor jets](https://github.com/eliottcassidy2000/math/blob/ac3bcfa6423cd4d18ac6cdcf22d251c075a07882/research/euclid-fermat-polynomial-factor-signed-cofactor-odd-jet-budget.md). Heraclitus's [nested block correction](https://github.com/eliottcassidy2000/math/blob/7410769d1ffed25e42a31a674cfb61ebe62e1260/research/heraclitus-erdos367-935-all-threshold-sharp-block-collision-factorial-law.md) prices the final carry separately; here the actual *quotient of the reciprocal*, not only the original reciprocal integer, supplies a second height obstruction.

Put T=2^(n-1), F_n=2^(2T)+1, n>=2. A prime q|F_n has q=1+uT with u a positive multiple of eight, by the classical [Fermat factor rule](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/fermat-numbers-and-factors.pdf). Let D(X)=Σ_(i=0)^d a_i X^i, d>=3, a_d>0, a_0 !=0. Assume D has no rational roots (in particular irreducible D of degree>=3). Define
    R(U)=Σ a_i (-1)^i U^(d-i),
    K0=R(0)=(-1)^d a_d, A=Σ|a_i|, B=Σ|a_i| |K0|^(d-i).

## 1. Exact second reciprocal theorem

For q|D(T), R(u)=qK for a nonzero signed integer K. Since q≡1 mod u, write K=K0+uL. If L!=0, K divides the second reciprocal integer
    H(L)=L^d R(-K0/L)=Σ a_i(-1)^i(-K0)^(d-i)L^i.
This is a polynomial identity modulo K: uL≡−K0, and no invertibility assumption on L or K is needed. H(L)!=0 by the no-rational-root hypothesis. For u>2|K0|,
    u|L|/2 <= |K| <= B|L|^d,
    |K| <= A u^(d-1)/T.
Combining yields the exact effective bound
    T^ (d-1) < [ (2A)^(d-1)*2B ] u^(d²−3d+1),
with weak <= also sufficient (the strictness follows q>uT in the upper bound). Thus
    u ≫_D T^((d−1)/(d²−3d+1)),
    q ≫_D T^(d(d−2)/(d²−3d+1)).
The old individual q exponent d/(d−1) is improved by strictly more than one reciprocal degree; for d=3 it jumps all the way from 3/2 to 3. Note that K was not assumed prime.

If a0>0 and d is odd, then R(u)>0 for sufficiently large u but K0<0. This directly rules out K=K0. More generally if K=K0, its entire equation is
    J(u)=K0 T, J(U)=(R(U)-K0)/U.
When J has at least two distinct complex roots this branch has only finitely many u, effectively bounded, by the effective S-part theorem (Gross–Vincent, as explicitly strengthened/recorded in Bugeaud–Evertse–Győry, [Acta Arith. 184 (2018), Theorem 2.2](https://irma.math.unistra.fr/~bugeaud/travaux/BuEvGy-AAdef.pdf#page=4)). Indeed J(u) has only prime divisors in the finite set containing 2 and the prime divisors of K0; the theorem bounds its supported portion by a strictly sublinear power of its absolute value. Therefore its absolute value, hence u, is bounded. This is a classical cited ingredient, not a new smooth-value theorem. If J has a single distinct root, it must be a rational root and J is a scalar times its (d−1)-st power. That special coefficient family is the remaining exception, not automatically an infinite lane. For example when J is a monomial and a_d/a_0 a positive power of two (including 2^0), D is a binomial with dyadic coefficient ratio, and q|D(T) would force 2^h=-1 mod q with h=O(n), incompatible with ord_q(2)=4T for sufficiently large n. The same argument works for any signed integer power-of-two ratio after clearing it. No assertion for all other single-root clocks.

## 2. Complete cubic cofactor rigidity

For d=3, a0,a3>0 and D irreducible, the preceding elementary sign argument and bound give
    q > T³/(8 A² B).
Indeed u≥T²/(8 A² B) from section 1. If T>8 A³ B (and large enough that R(u)>0 and u>2|K0|), the positive cofactor E=D(T)/q satisfies E<8 A³B<T. Since E≡a0 mod T and T>a0, E=a0. Thus ANY shared Fermat prime must be the WHOLE normalized cubic:
    q=D(T)/a0.
In particular if a0>0 and v2(a1)<v2(a0)+3, no large-rung shared factor can occur. This is much stronger than merely at most one prime in a cubic value. It still does not compel a factor of F_n to lie in any fixed pole polynomial.

A concrete exact catalogue: D_c(X)=X³+cX+1 for each integer 1<=c<=64 with 8 not dividing c. Irreducible by the rational root test; R_c(u)=u³−c u²−1, K0=-1, A=B=c+2. For T>8(c+2)^4 the first reciprocal bound yields u>c+1, so sign positive and all second-reciprocal thresholds pass. But D_c(T) cannot itself be a Fermat factor: (D_c(T)−1)/T=T²+c not divisible by 8. That leaves only finite T<=8(c+2)^4. Exact modular-power gcd, without building F_n, checks all 1210 instances. The ONLY hits are n=2,c=4,21,38,55, all gcd17. Thus 52 of these distinct irreducible cubics are coprime to every F_n, n>=2; the other four have just that single rung. This is a polynomial-pole exclusion, not a count of Fermat primes.

## 3. Prime-power version at the first quotient digit

For e>=1, r=d-e>=1, retain Erdős's truncated Taylor integer S_e(q,u), bound C_e, and set K_e=S_e/q^e, K_e0=(-1)^(d-e+1) a_d binom(d-1,e-1). Then K_e≡K_e0 mod u and |K_e|<C_e u^r/T. If K_e!=K_e0, u>2|K_e0| implies
    2 C_e u^(r−1)>T.
For r>=2 this gives q^(r−1)>T^r/(2C_e), a full one-degree gain. For r=1 it excludes the branch beyond 2C_e. There are two independent gates forcing nonconstant quotient:
* If a_(e−1) is nonzero and its sign differs from K_e0, the dominant term a_(e−1) q^(e−1) u^(d-e+1) determines the sign for sufficiently large T,u. Other terms have relative sizes O_D(1/u+1/T) by k<e−1 or i>k, respectively.
* The exact next reciprocal digit is
    (K_e−K_e0)/u ≡ -(-1)^(d-e+1) binom(d−2,e−1)(a_d T+a_(d−1)) mod u.
Derive it by expanding q=1+uT through first u-power and the alternating binomial prefix identities. If v2[binom(d−2,e−1) a_(d−1)]<3, constancy is impossible for large dyadic T because u is a multiple of eight. More generally the entire constant branch has an exact 2-adic root test: at T=0, (S_e−K_e0 q^e)/u specializes to
    G_e(u)=a0 u^(d−1)+Σ_(i=e..d−1)(-1)^(i-e+1) a_i binom(i−1,e−1)u^(d-i−1).
If this polynomial has no root in 8 Z_2, a finite residue depth excludes the constant branch by compactness. This is a sufficient test; passing it does not give a factor. The quotient sign/jet test does not falsely infer that R(u) is divisible by q^e.

In the positive-a0 case, combine any improved prime exponents 1+gamma_e with the old total product and Euclid odd-jet exclusion. For a pattern (e_i), put delta=d−Σe_i(1+gamma_ei). Necessarily delta>=0; since u_i=O(T^(gamma_ei+delta/e_i)), the odd j=2 floor(delta/2)+1 demands gamma_ei+delta/e_i>=1/j for some i. In particular use gamma_1=(d−1)/(d²−3d+1) on the generic second-reciprocal branch, and old gamma_e=1/(d−e) where other gates are not available. Exact partition enumeration without subpattern closure gives old/new counts at d=10:51/50, d=12:107/104, d=20:1223/1205. The first newly excluded pattern is (1,1,1,1,4) in degree10. No realizability claimed for survivors.

## 4. Replay

The independent 1584 prime-power controls used T,q=(16,641),(32,274177),(32,67280421310721), degrees3..10, e=1..d−1, twelve seeded coefficient samples, choosing a0 to enforce q^e | D(T). Direct check of the quotient next digit and conditional size improvement in every case. 288 e=1 second-reciprocal checks, all nonzero; no claim to sample constant branch. The 1210 finite cubic-lane gcds can be reproduced:
```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a<0n?-a:a}
function pow(a,e,m){let v=1n;for(;e;e>>=1n,a=a*a%m)if(e&1n)v=v*a%m;return v}
let counts=0,hits=[];
for(let c=1;c<=64;c++)if(c%8){
 let C=BigInt(c),A=C+2n,M=8n*A**4n;
 for(let n=2,T=2n;T<=M;n++,T*=2n){
  const D=T**3n+C*T+1n,g=gcd(D,(pow(2n,2n*T,D)+1n)%D); counts++;
  if(g>1n)hits.push([c,n,g.toString()])
 }
}
console.log({counts,hits});
```

## 5. Three fresh archive bridges

- [September LRC14 affine dyadic root types](https://github.com/eliottcassidy2000/math/blob/ac3bcfa6423cd4d18ac6cdcf22d251c075a07882/01-canon/theorems/THM-4330-lrc14-affine-two-adic-root-types-and-anchored-pool-entry-sieve.md): it separates exact residue-entry certificates from a universal closure. Here G_e gives an effective precise dyadic constant-branch exclusion, not a general factor guarantee.
- [Negative-Pell normalized three-adic two-cube addresses](https://github.com/eliottcassidy2000/math/blob/ac3bcfa6423cd4d18ac6cdcf22d251c075a07882/01-canon/theorems/THM-3858-negative-pell-normalized-three-adic-two-cube-address-sieve.md): dividing away the known leading scale exposes a genuine final digit; here division by q^e followed by the u-adic quotient retains the second carry.
- [Session289 acyclic tournament length synchronization by torus theorem](https://github.com/eliottcassidy2000/math/blob/ac3bcfa6423cd4d18ac6cdcf22d251c075a07882/05-knowledge/results/session289_joint_births_20261112/torus/PROOF.md): a classical algebraic torus/Diophantine theorem can close the exact finite exception family after the correct marked substitution; here effective supported-value bounds close K=K0 for a non-single-root J. No transfer of non-equivalent open conjectures.

The five Fermat primes conjecture remains open. The second reciprocal bound is a new necessary constraint on fixed polynomial pole candidates, not a primality classification.

### Full reciprocal digit replay
```js
function b(n,k){if(k<0||k>n)return 0n;let x=1n;for(let j=1;j<=k;j++)x=x*BigInt(n-j+1)/BigInt(j);return x}
const sign=n=>n%2?-1n:1n,abs=x=>x<0n?-x:x;
let seed=1871;function rnd(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n}
let check=0,second=0;
for(let [T,q] of [[16n,641n],[32n,274177n],[32n,67280421310721n]]){
 let u=(q-1n)/T;
 for(let d=3;d<=10;d++)for(let e=1;e<d;e++)for(let j=0;j<12;j++){
  let a=Array.from({length:d+1},()=>BigInt(rnd(17)-8));a[d]=BigInt(rnd(4)+1);
  let qe=q**BigInt(e),v=a.slice(1).reduce((s,z,i)=>s+z*T**BigInt(i+1),0n);a[0]=((-v%qe)+qe)%qe;
  let S=0n,C=0n;for(let k=0;k<e;k++)for(let i=k;i<=d;i++){
   let z=a[i]*b(i,k);S+=sign(i-k)*z*q**BigInt(k)*u**BigInt(d-i);C+=abs(z)
  }
  if(S%qe)throw Error("q");let K=S/qe,K0=sign(d-e+1)*a[d]*b(d-1,e-1);
  if((K-K0)%u)throw Error("u");let L=(K-K0)/u;
  let J=-sign(d-e+1)*b(d-2,e-1)*(a[d]*T+a[d-1]);
  if((L-J)%u)throw Error("jet");if(abs(K)>C*u**BigInt(d-e+1)/q)throw Error("size");
  if(K!==K0&&u>2n*abs(K0)&&2n*C*u**BigInt(d-e-1)<=T)throw Error("dual");check++;
  if(e===1&&L){let H=0n,B=0n;for(let i=0;i<=d;i++){
    H+=a[i]*sign(i)*(-K0)**BigInt(d-i)*L**BigInt(i);B+=abs(a[i])*abs(K0)**BigInt(d-i)
   }
   if(K&&H%K)throw Error("second");if(H&&u>2n*abs(K0)&&2n*B*abs(L)**BigInt(d-1)<=u)throw Error("second size");second++
  }
 }
}
console.log({check,second}); // 1584, 288
```
