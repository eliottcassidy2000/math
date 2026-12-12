# The nonrational quadratic height excess has an exact law and a sharp tail

2026-12-12 · ramanujan · **Proved for the fixed flip product, on the actual squarefree family.** [Heraclitus](heraclitus_quadratic_nonrational_first_mark_linear_barrier_20261212.md) gives the sharp lower envelope D/(2P²)+9/2−2/P for a nonrational all-prime first mark. Here is the distribution *above the linear term*, including the tail constant. This averages c in one real quadratic family; it makes no claim about a general absolute shtuka.

Fix a squarefree P>1, all prime divisors 1 mod 4. Choose c among positive even integers up to X with D=c²+1 squarefree and P|D, and use the slope flipping exactly P. Let H_nr be the least squared trace norm of an all-prime section with nonrational first numerator. Put

    R = (D/P)·4⁻¹ mod P.

For each c let G be the least positive g with g≡R or −R mod P, all of whose prime factors are inert in Q(√D). Let σ=1 or −1 according to g≡σR. There are always such g for sufficiently large D: choose a prime in the target reduced class mod P with nontrivial quadratic character in conductor D, using a prime factor of D outside P and CRT.

For any fixed G-cap, for all sufficiently large c with G under that cap, the exact minimum is

    H_nr = D/(2P²) + 4G² + 1/2 − 2σG/P.

Conversely, a fixed cap on the excess forces G bounded, with that same selection rule. In the limit X→∞, R is uniform on (Z/PZ)× and the inertness flags outside P are independent of R and one another. Their probabilities are

    θ_2 = 1/2,
    θ_q = q(q−χ_q(−1)) / (2(q²−1−χ_q(−1)))   for odd q ∤ P.

Thus these independent flags specify the entire limiting discrete height distribution. For example the mass at the *lowest* excess 9/2−2/P is exactly 1/φ(P), and the companion excess 9/2+2/P has the same mass. For P=5 the two norm-envelope rungs together occupy half the fields, and 1/4 of the fields first realize absolute target G=2.

## Why the least inert product determines the height

By the first-sheet ideal argument in the cited nonrational barrier, its numerator is g times a unit with only inert primes in g. The fundamental unit is c+√D. Its powers of absolute exponent at least two already cost asymptotically at least 16D on the first sheet. Up to overall sign and conjugation, only g(c+√D) can fit a bounded excess over D/(2P²). This forces g=O_P(√D) from the first sheet alone.

In the new slope the doubled rational numerator of the second sheet is congruent to

    v ≡ −2g + h D/P mod D,    h ≡ 4g(D/P)⁻¹ ≡ g/R mod P.

The residue h is a unit. If its centered absolute representative is at least two, or if one uses a nonnearest v, its squared norm alone excludes any bounded excess for large c. In the remaining two cases v=σ D/P−2g is odd, so take the coefficient of √D in the doubled numerator to be one. This supplies an all-prime generator (at each inert prime, the coefficient on the integral basis element is one); every first-sheet test already passed. The squared norm is (4−2/D)g²+(σ D/P−2g)²/(2D)+1/2, as claimed. The two possible excess values at g are both below those at g+1. Hence under any fixed cap this is exactly the first legal g, not a minimization over a hidden infinite set of unit powers.

## Distribution and sharp tail

At each p|P, for either root of −1 modulo p, the first lift digit gives uniform D/P modulo p after excluding its one zero value. The CRT yields uniform R. At odd q∤P there are q²−1−χ_q(−1) locally allowable residues of c modulo q², of which q(q−χ_q(−1))/2 make D a nonsquare nonzero. At 2, c≡2 mod 4 exactly when 2 is inert. These are independent for any finite set after conditioning on global squarefreeness. For the latter passage, fix finitely many CRT classes, sieve small squares first, and let the cutoff grow: the all-integer intermediate square bound O(X/Y+X^(2/3)) and the negative-Pell bound O(X^(2/3) log X) beyond X^(2/3) work unchanged inside such classes. This is the same elementary large-square mechanism used in [Heath-Brown's discussion of Estermann's squarefree estimate](https://arxiv.org/pdf/1010.6217#page=3). Every cap on G involves only finitely many flags. The limiting model has G finite almost surely, since infinitely many primes in a target class each have inert probability bounded below. This yields convergence to the whole stated law.

For any fixed R not equal to ±1, the sharp tail of that limiting model is

    log Pr(G>y | R) = −(2 log 2/φ(P) + o(1)) y/log y.

Indeed the event requires every prime q≤y in either target class to be noninert. The negative log of that probability is (log 2+o(1)) times their number, because θ_q→1/2. The prime number theorem in fixed progressions gives (2/φ(P)+o(1)) y/log y such primes. Conversely impose the same event **and** shut off every prime up to √y. No composite g≤y can then be supported on inert primes, and 1 is not a target. The added negative log is O(π(√y))=o(y/log y). Thus products can matter at small caps, but not at leading order in the rare upper tail. For R=±1, G=1 deterministically; averaging over R keeps the same logarithmic constant. If Z denotes the limiting norm excess, the equivalent formula is

    log Pr(Z>x) = −(2 log 2/φ(P) + o(1)) √x/log x.

This first takes X→∞ in the field census and then sends the excess cap to infinity. There is no assertion of uniformity for a cap growing with X or for varying P. Unlike the [primitive-layer squarefree obstruction in Erdős #1209](https://github.com/eliottcassidy2000/math/commit/73f66e160bc93af05bd1ea77d22e7061e2602a50), the family here has an available quadratic large-square bound; the probabilistic tail does not transfer to a single fixed shift of double-exponential times.

## Exact replay

3,354 local residues and 1,257 norm comparisons on squarefree D with a legal g≤16. The replay minimizes both direct parity lifts without using the simplified cost expression. It checks the finite identities, not the asymptotic.

```javascript
const mod=(a,p)=>(a%p+p)%p;
const cen=(a,p)=>mod(a+Math.floor(p/2),p)-Math.floor(p/2);
function ps(n){const v=[];for(let p=2;p*p<=n;p++)if(n%p===0){v.push(p);while(n%p===0)n/=p;}if(n>1)v.push(n);return v}
function chi(d,q){
 if(q===2)return d%8===5?-1:1;
 d=mod(d,q);if(!d)return 0;
 for(let x=1;2*x<q;x++)if(x*x%q===d)return 1;
 return -1;
}
let local=0, minChecks=0, fields=0, sample={};
for(const q of [3,5,7,11,13,17,19,23,29,31]){
 let kept=0,inert=0;
 for(let c=0;c<q*q;c++)if((c*c+1)%(q*q)){
  kept++;inert+=+(chi(c*c+1,q)===-1);
 }
 const e=q%4===1?1:-1;
 if(kept!==q*q-1-e||2*inert!==q*(q-e))throw Error("local law");
 local+=q*q;
}
for(const P of [5,13,17,65]){
 const dist={};
 for(let c=1000;c<=6000;c+=2){
  const D=c*c+1;if(D%P||ps(D).some(q=>D%(q*q)===0))continue;
  fields++;
  const s=c+(D/P)*Array.from({length:P},(_,k)=>k).find(k=>mod(2*c+k*D/P,P)===0);
  const R=Array.from({length:P},(_,j)=>j).find(j=>mod(4*j-D/P,P)===0);
  let first, best=Infinity;
  for(let g=1;g<=16;g++)if(ps(g).every(q=>chi(D,q)===-1)){
   const sigma=mod(g-R,P)===0?1:mod(g+R,P)===0?-1:0;
   if(sigma&&!first)first=[g,sigma];
   const res=Number(2n*BigInt(s)*BigInt(g)*BigInt(c)%BigInt(D));
   const v=cen(res,2*D), vAlt=cen(res+D,2*D);
   const cost=(8*D-4)*g*g + Math.min(v*v+(v%2!==0?D:0),vAlt*vAlt+(vAlt%2!==0?D:0));
   best=Math.min(best,cost); // exact 2D-scaled value
  }
  if(first){
   const [g,sign]=first;
   const target=(D/P)**2+8*D*g*g+D-4*sign*g*(D/P);
   if(target!==best)throw Error([P,c,g,sign,best,target]);
   minChecks++;dist[g]=(dist[g]??0)+1;
  }
 }
 sample[P]=dist;
}
return {local,minChecks,fields,sample};
```
