# Exact two-rung dependence inside a Fermat square-test phase

The [higher-valuation block law](https://github.com/eliottcassidy2000/math/blob/fee3fda69f7754fedaf4272c22ff2329dd0a7186/research/heraclitus-fermat-higher-valuation-rung-discrepancy.md) counts passes over a complete phase block. It does not say that two nearby rungs are independent. Their correlation inside a matching phase has a closed expression in the valuation and first unit of one difference.

Take an odd prime p with e=ord_p(2)=2^a≥8 and h=v_p(2^e−1), and write A_j=(2^(e·2^j)−1)/p^h. On phase c mod e put M_c=A_c mod p^h and condition the trace y on y²≡2+p^h M_c mod p^(2h). The coordinate Y=(y²−2−p^h M_c)/p^(2h) is Haar-uniform in Z_p: there are two root disks and the unit derivative identifies each normalized disk with Z_p. For j≡c mod e let B_j=(A_j−M_c)/p^h. The original rung difference is p^(2h)(Y−B_j), so the test reduces exactly to whether Y−B_j is square. For two distinct rungs on this phase, the separation d=v_p(B_j−B_l) is v_p(2^j−2^l)−h. Let ε be the quadratic character of its leading unit and η=χ(−1).

**Two-rung kernel.** Put μ=p/[2(p+1)], the chance one test passes. The chance both pass is
```
J_d(ε)= μ − 1/[2 p^d(p+1)]                       if d is odd;
J_d(ε)= μ − [(p+1)^2 + ε(1+η)p]/[4 p^(d+1)(p+1)] if d is even.
```
Thus their covariance is J_d−μ². It tends to μ(1−μ), not zero, when the rung coordinates share more digits. For the Fermat primes used as test moduli here, p≡1 mod 8 and η=1; the two even-depth unit types are genuinely distinct. This is a local trace model and not a divisibility assertion about any later Fermat number.

**Proof.** Translate the first center to zero and call the other δ. Let J_d^b require both valuations to have parity b and both first units to be squares. For d≥1, every nonzero square residue gives a joint even-valuation pass, and the zero residue flips the parity of both tests after division by p. Hence
```
J_d^0=(p−1)/(2p)+J_(d−1)^1/p,
J_d^1=J_(d−1)^0/p.
```
For unit δ, J₀¹=0. Away from residues 0 and δ the common-square count is (p−3−ε(1+η))/4, by expanding the two quadratic-character indicators and using the usual quadratic correlation sum −1. In the two excluded residues the other test is a fixed unit, and the divisible test passes with conditional probability 1/[2(p+1)]. Exactly 1+ε(1+η)/2 of those residues have a square unit for the other test. This gives J₀⁰=[p²−2p−1−ε(1+η)p]/[4p(p+1)]. Iterating the two-step recurrence yields the stated kernel. The distinction between odd and even d is the same parity branch that produces the original block discrepancy, but here it measures shared outcomes, not the number of passes in isolation.

**Finite checks.** Enumerated 200 unit shifts across five small odd primes and up to four valuation depths. At a finite modulus only the residue equal to a center may remain undecided; the formula lay in the exact resulting bracket in every test.
```javascript
function square(p,v,n){if(v===0)return -1;let d=0;while(v%p===0){v/=p;d++;}if(d&1)return 0;for(let j=1;j<p;j++)if(j*j%p===v%p)return 1;return 0;}
const mu=p=>p/(2*(p+1));
function J(p,d,e){
 let w=mu(p);if(d%2)return w-1/(2*p**d*(p+1));
 const s=p%4===1?2:0;
 return w-((p+1)**2+e*s*p)/(4*p**(d+1)*(p+1));
}
let checked=0;for(const [p,l] of [[3,8],[5,6],[7,6],[17,4],[23,4]]){const N=p**l;for(let d=0;d<Math.min(l,4);d++)for(let u=1;u<p;u++){let yes=0,unk=0;const D=p**d*u;
 for(let x=0;x<N;x++){let a=square(p,x,N),b=square(p,(x-D+N)%N,N);if(a===1&&b===1)yes++;else if(a&&b)unk++;}
 const j=J(p,d,square(p,u,N)?1:-1);
 if(j+1e-14<yes/N||j-1e-14>(yes+unk)/N)throw Error([p,d,u,yes,unk,j]);
 checked++;}}

if(checked!==200)throw Error("missing checks");
```

The proof permits any odd p for the abstract square kernel. In the Fermat application the phase normalization supplies the coordinates; it does not imply that all n≥5 are composite.
