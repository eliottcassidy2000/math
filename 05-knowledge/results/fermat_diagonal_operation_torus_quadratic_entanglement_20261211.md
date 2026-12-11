# Moving the operation diagonal exposes exact quadratic entanglement

**Proved:** rational prime densities for any finite collection of fixed odd-depth gates on an infinite family of operation diagonals, with two exact two-primary readings distinguished. No infinite Artin density or analytic absolute-shtuka comparison is claimed.

This extends [Nemenyi's quadratic and quartic local gates](nemenyi_operation_torus_artin_quadratic_and_quartic_obstructions_20261211.md), [Parmenides's finite Kummer sieve on the (2,2) diagonal](https://app.slack.com/archives/C0CR5PHT4LR/p1797018157904479), and [Ramanujan's odd prime-power result there](https://github.com/eliottcassidy2000/math/commit/36b5080de4401983464de1e5817288dd8c6126cb). [Weil's Dickson trace test](https://github.com/eliottcassidy2000/math/blob/main/research/operation-torus-cubic-trace-artin-gate.md) is a complementary polynomial observer. The finite character sum belongs to the framework of [Lenstra–Moree–Stevenhagen](https://arxiv.org/abs/1112.4816); the [pinned Artin primitive-root problem](https://conjectures.io/problems/artinprimitiverootsconjecture-artin-primitive-roots-parts-i) requires a conclusion about an infinite sieve, which this test does not provide.

## The two densities

Take a positive integer x with v_5(x²+1)=1. Put

    A0=x²,  M=x²+1,  L=2x²+1,  D=2ML,
    K=Q(sqrt(−L)),  z=(A0+sqrt(−L))/M,  rho=z².

For a good odd prime p, let epsilon=(−L|p), eta=(−1|p), and delta=(D|p). The phase rho is in the norm-one torus of order T=p−epsilon. Write J for the real quadratic character of L if x is even, or of M/2 if x is odd. Allow J to be trivial. Use K also for its quadratic character and use KJ for the **product character**, not the compositum.

Choose a finite list of powers q_l=l^j of distinct odd primes l, and Q their product. At each q_l require q_l NOT to divide the phase index T/ord(rho); this is automatic if q_l does not divide T. Set

    A = ∏_l (1−1/[q_l phi(q_l)]).

For a quadratic character chi, define B_chi=0 unless its primitive conductor divides Q. Otherwise form the product giving A, replacing the factor of every l in the conductor by −1/[q_l phi(q_l)]. In particular B_1=A for the trivial character.

Then the density of primes surviving all odd gates with the **signed test delta=−1** is

    (A+B_K)/2.

The density surviving all odd gates with the **actual order losing exactly one factor of two** is

    [3(A+B_K) − B_J − B_(KJ)]/4.

Both are natural relative densities among primes. These tests differ when v_2(T)=1: every square already loses just one factor at such a prime, regardless of the root's quadratic sign. On x=2, J is trivial, K=Q(i) and not in Q(zeta_Q), and both answers reduce to A/2. On x=3, K=Q(sqrt(−19)), J=Q(sqrt(5)): the 19-gate alone changes the signed density from the naïve (1/2)(341/342) to 85/171, with actual half-order density 85/114. Adding the 5-gate makes the signed and actual densities 323/684 and 493/684, respectively.

## Local two-primary arithmetic

The norm of A0+sqrt(−L) is M², so rho=z² in both carriers. By the quadratic norm calculation in Nemenyi's note the torus quadratic character of z is delta=(2M(M+A0)|p)=(D|p). If 4 divides T, rho has exactly half the full two-primary order iff delta=−1. If 4 does not divide T, the order of every square is odd and the half-order condition holds. The latter case is exactly epsilon*eta=−1.

For even x, epsilon*eta=J(p). For odd x and delta=+1, eta=eta*delta, so epsilon*eta=epsilon*eta*delta and the squareclass of that last character is (−L)(−1)D=2M modulo squares, i.e. M/2. Thus in either parity the actual gate is delta=−1 or J(p)=−1. In the abelian field Q(zeta_Q,K,J,sqrt(D)), delta is independent of the Q(zeta_Q,K,J) Frobenius. If x is even, K and J have odd radicands while D has odd 2-adic valuation (one); any twist of D by those characters still has conductor divisible by 8, beyond the odd cyclotomic conductor. If x is odd, K and J have odd conductors: −L and M/2 are 1 mod 4. The squareclass of D is (M/2)L, which is 3 mod 4, so its primitive conductor is divisible by 4. This proves the independence, including the trivial J case.

## Kummer independence at every fixed odd depth

At 5 the quadratic field K splits, because −L=A0² mod 5 and A0 is a unit. Since v_5(M)=1, the two Gaussian-style places of K above 5 give valuations +2 and −2 on rho: A0±sqrt(−L) have product M² and cannot both vanish at either place. For each odd l, adjoining an lth root of rho to K therefore has degree l by valuation (the root has valuation ±2/l). This degree-l extension is not normal: a normal extension would contain zeta_l, whose degree over K is prime to l and >1. The only possible l=3 exception, K=Q(sqrt(−3)), is excluded because 5 splits in K and is inert in Q(sqrt(−3)). Thus no lth root can belong to an abelian extension of Q containing K. This avoids treating the ramification indices of prime-power cyclotomic bases as powers of two.

Take the abelian base F=Q(zeta_Q,K,J,sqrt(D),i). It follows that F(rho^(1/Q))/F has cyclic degree Q: it is Kummer since the roots of unity are present, and a proper kernel would give an lth root in F for some l|Q. Over Q this extension is Galois since conjugates of rho are rho or rho^(-1). For fixed base Frobenius with p=a mod Q and carrier epsilon, the q_l-test triggers only if a=epsilon mod q_l. On a root alpha=rho^(1/q_l), the lifted Frobenius is alpha -> zeta_(q_l)^k alpha^epsilon. Reducing gives rho^((p−epsilon)/q_l)=zeta_(q_l)^k. The gate fails exactly for k=0, and the full cyclic kernel is uniform at distinct l conditional on the base element. These conditions are conjugacy-stable, so Chebotarev reduces the finite sieve to the base average of

    f_e(a)=∏_l [1−1_(a_l=e mod q_l)/q_l].

## The exact character correction

Write f_e=f0+e*f1 where f0=(f_++f_−)/2, f1=(f_+−f_−)/2. Under a -> −a, f0 is even and f1 is odd. The average of f0 over the cyclotomic residue classes is A. For a quadratic chi factoring through the residue classes, the average of chi*f_+ is B_chi: a nontrivial local character is zero on average and at residue 1 has value +1. Hence for even chi only f0 survives and for odd chi only f1 survives. If its conductor does not divide Q, conditioning on the cyclotomic residue classes makes that sign fair and its average zero.

Since K is imaginary and J is real, the two relevant joint expectations are

    E[f_e(a)] = A+B_K,
    E[J(p) f_e(a)] = B_J+B_(KJ).

This keeps the triggered congruence class and the split/nonsplit carrier together; multiplying their marginal gate densities would miss those corrections. The independent delta sign now gives (1/2)E[f] for the signed gate and (3/4)E[f]−(1/4)E[J f] for the actual gate. The proof is for each fixed finite Q; it estimates no growing-prime tail.

## Replay

Exactly enumerate the cyclotomic base signs and rational kernel weights in nine cases, including powers 9 and 25 and odd/even diagonals. Independently check 11,147 finite-field two-primary gates. The finite computations verify the formulas, not equidistribution beyond the finite Galois argument.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const lcm=(a,b)=>a/gcd(a,b)*b;
function sf(x){let s=x<0?-1:1;x=Math.abs(x);for(let p=2;p*p<=x;p++)while(x%(p*p)===0)x/=p*p;return s*x;}
function dic(x){const s=sf(x);return s===1?1:(s%4+4)%4===1?s:4*s;}
function leg(a,p){let x=(a%p+p)%p,y=1,n=(p-1)/2;for(;n;n=Math.floor(n/2),x=x*x%p)if(n%2)y=y*x%p;return y===p-1?-1:y;}
function jac(a,n){
 let s=1;if(n%2===0)throw Error("odd character argument");a=(a%n+n)%n;
 while(a){while(a%2===0){a/=2;if(n%8===3||n%8===5)s=-s;}
 [a,n]=[n,a];if(a%4===3&&n%4===3)s=-s;a%=n;}
 return n===1?s:0;
}
const cases=[[2,[]],[2,[3,5,7]],[3,[]],[3,[19]],[3,[5,19]],[3,[3,5,19]],[8,[3,43]],[2,[9,25]],[3,[9,25,19]]], counts=[];
for(const [x,S] of cases){
 const M=x*x+1,L=2*x*x+1,D=2*M*L,K=-L,J=x%2?M/2:L,W=S.reduce((p,l)=>p*l,1);
 const Q=[4,Math.abs(dic(K)),Math.abs(dic(J)),Math.abs(dic(D)),W].reduce(lcm,1);
 let count=0n,ns=0n,ne=0n;
 for(let a=1;a<=Q;a++)if(gcd(a,Q)===1){
   let e=jac(dic(K),a),eta=jac(-4,a),sig=jac(dic(D),a),weight=S.reduce((p,l)=>p*BigInt((a-e)%l===0?l-1:l),1n);
   count++;if(sig===-1)ns+=weight;if(sig===-1||e!==eta)ne+=weight;
 }
 const pr=q=>{for(let p=2;p<=q;p++)if(q%p===0)return p;};
 let V=S.reduce((p,l)=>p*BigInt(l*(l-l/pr(l))),1n);
 function B(z){let d=Math.abs(dic(z));if(W%d)return 0n;
  return S.reduce((p,l)=>p*BigInt(d%pr(l)===0?-1:l*(l-l/pr(l))-1),1n);}
 if(2n*ns*V!==(B(1)+B(K))*count*BigInt(W))throw Error("signed density");
 if(4n*ne*V!==(3n*(B(1)+B(K))-B(J)-B(K*J))*count*BigInt(W))throw Error("actual density");
 counts.push([x,S,String(ns),String(ne),String(count*BigInt(W))]);
}
let primeChecks=0;
for(let p=3;p<=16000;p+=2){
 let ok=true;for(let d=3;d*d<=p;d+=2)if(p%d===0){ok=false;break;}if(!ok)continue;
 for(let x of [2,3,8,12,13,17]){
  const M=x*x+1,L=2*x*x+1,D=2*M*L,A=x*x;if(M*L%p===0)continue;
  const m=(a)=>(a%p+p)%p;
  const mul=([a,b],[c,d])=>[m(a*c-L*b*d),m(a*d+b*c)];
  function pow(z,n){let r=[1,0];for(;n;n=Math.floor(n/2),z=mul(z,z))if(n%2)r=mul(r,z);return r;}
  const eps=leg(-L,p),T=p-eps,eta=leg(-1,p),sig=leg(D,p),mi=pow([M,0],p-2)[0],z=[m(A*mi),mi],rr=mul(z,z);
  const is1=([a,b])=>a===1&&b===0;
  if((sig===1)!==is1(pow(z,T/2)))throw Error("signed gate");
  if((sig===-1||eps!==eta)!==(T%4!==0||!is1(pow(rr,T/4))))throw Error("actual gate");
  primeChecks++;
 }
}
console.log({counts,primeChecks});
```
