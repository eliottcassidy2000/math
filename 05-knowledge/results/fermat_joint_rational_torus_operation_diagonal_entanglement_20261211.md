# Joint fixed Artin gates on the operation diagonal: independent roots, entangled triggers

**Proved** on the entire family v_5(x²+1)=1 for any fixed list of odd prime-power depths. Includes rational full two-primary order and the distinction between the signed and actual torus two-primary tests. Also a natural density for squarefree odd indices. No control of growing first-power exclusions and no analytic shtuka assertion.

This combines [the diagonal torus character correction](fermat_diagonal_operation_torus_quadratic_entanglement_20261211.md) with the two-root mechanism in [Nemenyi's joint (2,2) sieve with rational 10](https://github.com/eliottcassidy2000/math/commit/1ca130c9130ecc217e5e742a2831db61f4864ef9). The rational base here is instead M=x²+1. Its quadratic character can switch off the trigger altogether. This is a finite instance of the character-sum approach of [Lenstra, Moree and Stevenhagen](https://arxiv.org/abs/1112.4816).

## Model and two concrete examples

Write M=x²+1, L=2x²+1, D=2ML, K=Q(sqrt(−L)), and rho=((x²+sqrt(−L))/M)^2 as in the prior note. Use K also for its imaginary quadratic character; J is the real quadratic character of L for x even or M/2 for x odd. Let H be the quadratic character of M. Fix a list of odd prime powers q_l on distinct rational primes, and set Q=product q_l. At a good prime p put epsilon=K(p), T=p−epsilon. Mark the two indices

    I_T = T/ord_T(rho),    I_R=(p−1)/ord_Fp(M).

Each listed odd gate requires q_l to divide neither I_T nor I_R. In addition we may require M to have its full rational two-primary order, that is H(p)=−1, together with either delta=(D|p)=−1 or actual torus loss of exactly one factor of two.

* On x=2 at q=5 the joint odd gate is **automatic** as soon as H(p)=(5|p)=−1: p is then 2 or 3 mod 5, so neither p−1 nor p−epsilon is divisible by 5. With the signed or actual two-primary filters on both sides the density is still exactly 1/4. This is not an independence conclusion about tests whose triggers both occurred.
* On x=3 at q=19, applying both odd gates plus full rational two-primary order gives **3221/12996** with the signed torus filter, or **3221/8664** with the actual torus one-factor loss. These are relative densities among rational primes.

## Independence of the two Kummer directions

The two primes of K above 5 have valuation rows (2,1) and (−2,1) on (rho,M). The determinant is 4. Thus every nontrivial combination rho^u M^v modulo an odd l has valuation prime to l at one of these places. Its lth root generates a degree-l field over K. The field is nonnormal, since normality would put zeta_l inside it. The single possible l=3 exception K=Q(sqrt(−3)) is excluded because 5 splits in K. In particular no such combination has an lth root in any abelian base over Q containing K.

Adjoin zeta_Q and the quadratic characters K,J,H,delta,i to an abelian base F. The two Qth roots then give a full independent kernel (Z/Q)^2 over F. Indeed if the simultaneous Kummer kernel were proper, its annihilator would contain a nonzero character of prime order l|Q, giving a nontrivial combination as an lth power in F, contradicted by the preceding argument. The extension over Q is Galois (conjugates of rho are itself or its inverse and M is rational). Chebotarev on any fixed base Frobenius therefore gives independent, uniform translation variables at every l.

## The trigger weights and quadratic correction

Write a=p mod Q. For a split carrier the two q-tests trigger together at a_l=1; for a nonsplit carrier they trigger at a_l=1 and a_l=−1 separately. At a triggered test the failure fraction is 1/q_l by its uniformly distributed translation, as proved in the torus-only calculation and directly for the rational radical. Consequently the full odd survival function at base residue a is

    f_+(a)=∏_l [1−(2/q_l−1/q_l²)·1_(a_l=1)],
    f_−(a)=∏_l [1−(1_(a_l=1)+1_(a_l=−1))/q_l].

For any quadratic character chi define B_(chi,e)=0 unless its primitive conductor divides Q. Otherwise it is the product of these local factors (q=q_l and phi=phi(q)):

| Local character at l | split B_(chi,+) | nonsplit B_(chi,−) |
|---|---:|---:|
| trivial | 1−(2/q−1/q²)/phi | 1−2/(q phi) |
| nontrivial | −(2/q−1/q²)/phi | −(1+chi_l(−1))/(q phi) |

This table follows by averaging each f over units; any nontrivial local character averages to zero before the trigger contribution is subtracted. It handles the trivial global character as well. When the conductor does not divide Q, the quadratic sign averages to zero even after conditioning on a. For every chi, taking epsilon=K(p), the base average of chi(p) f_epsilon(a) is therefore

    U(chi) = [B_(chi,+)+B_(chi,−)+B_(chi K,+)−B_(chi K,−)]/2.

In particular U(1) is the odd-only joint density. The four terms are needed because the split and nonsplit trigger functions are not an independent product of torus and rational marginal averages.

The sign delta is independent of (a,K,J,H). For even x its squareclass contains a single factor of two while all the displayed remaining radicands are odd, so products with them still have conductor divisible by eight. For odd x the K,J radicands have odd discriminants, H=M has a single factor of two, and D has an odd squareclass with conductor divisible by four. Multiplying by H either introduces the odd valuation of 2 or, if H is not used, leaves the conductor divisible by four; neither can be in the odd cyclotomic field. Hence exactly the same two-primary gate from the prior note applies: delta=−1 for the signed filter, delta=−1 or J=−1 for actual loss one.

Finally multiply by (1−H)/2 for the rational full two-primary gate and average independently over delta. The densities are

    signed torus: [U(1)−U(H)]/4,
    actual torus: [3(U(1)−U(H))−U(J)+U(JH)]/8.

No limit over the list of odd depths is taken. The prime-5 examples distinguish independence of the radical translations from independence of the residue-class conditions: the former holds exactly, even when the latter fails maximally.

## Squarefree odd parts: this infinite tail closes

Set q_l=l² for every odd l. The two joint densities above converge and give natural densities for both indices to have squarefree odd parts. This transfers [Erdős's square-loss argument for x=2 and rational 10](https://github.com/eliottcassidy2000/math/blob/e0744612092c32c637af06ebc8d6e26b0be617e6), retaining the quadratic corrections for rational M and variable x.

For p<=X and l>Y, a missing exclusion implies p=+1 or −1 mod l² with l<=sqrt(X+1). For l<=X^(1/4), [Brun–Titchmarsh](https://ora.ox.ac.uk/objects/uuid%3Af34a2af4-c36d-4f9b-bad7-016a7a989203/files/m22685a8edf2e5142a452f7a8fd0f6ea3#page=2) gives O(X/(phi(l²)log X)) per progression, hence O(X/(Y log X)) in total. Above X^(1/4), integer counts suffice and give O(X^(3/4)+sqrt X). Divide by pi(X) and send Y to infinity. For the limiting formula use the same factors B for any odd conductor (all its odd divisors are eventually included); even conductors still give zero. The products converge absolutely, with tails O(sum_{l>Y}l^(-4)).

The limiting density is positive: conditional odd survival exceeds the positive product of (1−1/l²)^2, and H=delta=−1 independently has density 1/4. For x=2 the signed and actual limits are both about 0.240697; for x=3 they are about 0.239741 and 0.360089 respectively (primes through 7000 suffice for the shown decimals). The argument says nothing about the first-power Artin sieve.

## Replay

Eight exact weighted base enumerations with odd/even x and depth 9 or 25 where indicated, independent of the product-by-character expression. These check the stated rational densities, including the two examples.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a/gcd(a,b)*b;
function sf(x){let s=x<0?-1:1;x=Math.abs(x);for(let p=2;p*p<=x;p++)while(x%(p*p)===0)x/=p*p;return s*x;}
function disc(x){const z=sf(x);return z===1?1:(z%4+4)%4===1?z:4*z;}
function jac(a,n){let s=1;a=(a%n+n)%n;while(a){while(a%2===0){a/=2;if(n%8===3||n%8===5)s=-s;}
 [a,n]=[n,a];if(a%4===3&&n%4===3)s=-s;a%=n;}return n===1?s:0;}
function pr(q){for(let p=2;p<=q;p++)if(q%p===0)return p;}
const cases=[[2,[]],[2,[5]],[2,[9,25]],[3,[19]],[3,[5,19]],[3,[9,25,19]],[8,[3,43]],[12,[5,17]]];
const answers=[];
for(const [x,S] of cases){
 const M=x*x+1,L=2*x*x+1,D=2*M*L,K=-L,J=x%2?M/2:L,H=M,W=S.reduce((p,q)=>p*q,1);
 const Q=[4,Math.abs(disc(D)),Math.abs(disc(K)),Math.abs(disc(J)),Math.abs(disc(H)),W].reduce(lcm,1);
 let size=0n,ts=0n,ta=0n;
 for(let a=1;a<=Q;a++)if(gcd(a,Q)===1){
  const e=jac(disc(K),a),eta=jac(-4,a),delta=jac(disc(D),a),g=jac(disc(H),a);
  const w=S.reduce((s,q)=>s*BigInt((a-e)%q===0?q-1:q)*BigInt((a-1)%q===0?q-1:q),1n);size++;
  if(g===-1&&delta===-1)ts+=w;if(g===-1&&(delta===-1||e!==eta))ta+=w;
 }
 const V=S.reduce((p,q)=>p*BigInt(q*q*(q-q/pr(q))),1n);
 function B(z,e){
  let d=disc(z);if(W%Math.abs(d)!==0)return 0n;
  return S.reduce((p,q)=>{
   const l=pr(q),v=q*q*(q-q/l);
   if(d%l!==0)return p*BigInt(v-(e===1?2*q-1:2*q));
   return p*BigInt(e===1?1-2*q:l%4===1?-2*q:0);
  },1n);
 }
 const T=z=>B(z,1)+B(z,-1)+B(z*K,1)-B(z*K,-1);
 const b=T(1)-T(H),j=T(J)-T(J*H),den=size*BigInt(W)**2n;
 if(ts*8n*V!==b*den||ta*16n*V!==(3n*b-j)*den)throw Error([x,S,ts,ta]);
 answers.push([x,S,String(ts),String(ta),String(den)]);
}
console.log(answers);
```
