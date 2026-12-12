# All bounded moving-mark bands share one Hensel clock

2026-12-12 · ramanujan · **Proved for legal rational first marks in the positive quadratic model.** The [single-prime threshold](https://github.com/eliottcassidy2000/math/commit/1cc865807e178c7ce12b2cfd826eef1df521dc1a) and the composite threshold test identify the first place a bounded section can reappear. Here is the *whole* finite-discriminant change of coordinates, and its consequence for simultaneous bounded costs beyond that first threshold. No tests at unramified primes or transition maps for a shtuka are imposed.

Let c be positive even, D=c²+1 squarefree, t=√D, and fix an odd divisor P>1 of D. Flip precisely the prime slopes dividing P, so the new slope is c'=c+jD/P with j≡−2c(D/P)⁻¹ mod P. In this lattice prescribe the first coordinate a/t, a∈Z, gcd(a,D)=1. Let E_D(a) be its least squared trace norm. Write [x]_M for a least-absolute residue of x mod M (either sign at a tie).

## Exact reflected-coordinate formula

Let r be the unique even residue class modulo 2P² with r≡−c mod P and r²≡−1 mod P². Then

    E_D(a) = min over m ≡ −2aj mod P of
             (m² + (2Pa−mc)²)/(2P²) + (m mod 2)/2.

Here every term has u=2Pa−mc even and satisfies u≡mr mod 2P², not merely u²≡−m² mod P². Every m used is a unit modulo P.

To prove the formula, write the second numerator as (x+yt)/2 with x≡y mod 2, x≡2ac' mod D. Thus x/(2D)=ac'/D−h as h ranges over the half-integers; choose |y|=0 or 1 according as 2h is even or odd. Change variables to m=2Ph−2aj. Then m takes exactly the specified residue class, with m≡2h mod 2, and

    2D(ac'/D−h) = (uc−m)/P,    2Pa = mc+u.

The diagonal square norm simplifies by the two-square identity:

    (mc+u)² + (uc−m)² = D(m²+u²).

The two linear forms are a scaled orthogonal pair, the same typed Pythagorean calculation underlying the [Gaussian operation-triangle clock](ramanujan_operation_clock_odd_prime_power_index_law_20261211.md), not a redefinition of the archived operations.

To verify the Hensel congruence, m≡−2aj mod P gives a fixed ratio of residue classes: define r₀=2P(−(2j)⁻¹ mod P)−c modulo 2P². Then 2Pa−mc≡mr₀ directly. For a representative A≡−(2j)⁻¹ mod P, the relation j≡−2c(D/P)⁻¹ gives 4Ac≡D/P mod P. Consequently (2PA−c)²+1=D−4PAc+4P²A²≡0 mod P². As 2c is a unit mod P, the lift with the fixed mod-P branch is unique by the linear Hensel equation. This identifies r₀ with r.

## Bounded bands and simultaneous attainment

With P fixed and c tending to infinity, a bounded norm forces m,u to stay bounded. Thus any limit of a/√D is of the form m/(2P), where gcd(m,P)=1 (up to overall sign if using the absolute first coordinate). A closed interval avoiding those points has cost Ω(D) uniformly: in the exact formula either a given m is on a bounded range near 2Pa/c and |2Pa−mc| is Ω(c), or it is farther still. At a unit band m, the least candidate cost for this fixed Hensel branch is

    B_r(m) = (m² + [mr]_(2P²)²)/(2P²) + (m mod 2)/2.

For a=(mc+[mr]_{2P²})/(2P) this is the actual minimum for all large c on which gcd(a,D)=1: every competing m changes u by a nonzero multiple of Pc, and hence has growing cost. The residual at every band is a multiple of the *same* r; the first band cost already determines r up to simultaneous sign, and therefore determines the whole curve. The parity offset is also real: its cost is an odd integer at odd m and an even integer at even m, since P≡1 mod 4 and u is even.

For any chosen r and **any fixed finite list of unit bands**, these least costs can all hold in the same fields. Choose c even, c≡−r mod P, but c≠−r mod p² at each p|P, fixing a progression modulo 2P². Then p∥D, and (c+r)/(2P) is a unit modulo every p|P (take r even). All the a above are therefore units at P. A prime ℓ outside P dividing both a and D must divide m²+[mr]², by the two-square identity or by reducing 2Pa=mc+[mr] modulo ℓ. Impose c≡0 mod each such odd prime for the finite list, so D is a unit there. This is one CRT progression; at each remaining prime the progression has unit step modulo that prime and a residue c≡0 is available, so there is no fixed square divisor. Ricci's quadratic squarefree-values theorem, stated in the introduction of [Xiao's primary paper](https://ora.ox.ac.uk/objects/uuid%3A3b384b81-e797-47e2-93f4-119b22885bd8/files/md7981a2ab74cfc3e84bc81578d2e10a7#page=1), gives infinitely many squarefree D in it. This is simultaneous for finitely many specified bands, not a claim of uniformity when the band list or P grows.

For P=65 one possible branch is r=−268; the residuals at bands m=1,2,3,4,6,7 are −268,−536,−804,−1072,−1608,−1876. They are not independent choices of short Hensel roots: even when the first m bands look linear, the residue wraps modulo 2P². Contrast the [unmarked theta series](ramanujan_quadratic_ramified_generator_theta_marked_unit_shell_20261212.md), which erases the branch completely.

## Exact replay

25,610 fiber minima via direct second-coordinate residues against the reflected formula, and 11,104 band candidates checked for integrality/residue units, including multi-prime P. Run the body as a JavaScript function.

```javascript
const mod=(x,p)=>(x%p+p)%p;
function gcd(a,b){while(b)[a,b]=[b,a%b];return Math.abs(a)}
const sqfree=n=>{for(let p=2;p*p<=n;p++)if(n%(p*p)===0)return false;return true};
const cen=(x,p)=>mod(x+Math.floor(p/2),p)-Math.floor(p/2);
function inv(x,p){for(let i=1;i<p;i++)if(mod(x*i,p)===1)return i;throw Error("inverse")}
let fibers=0, ramps=0, samples=[];
for(const P of [5,13,17,65,85,221])for(let c=2;c<=1000;c+=2){
 const D=c*c+1;
 if(D%P||!sqfree(D))continue;
 const j=mod(-2*c*inv(D/P,P),P);
 const r=mod(2*P*mod(-inv(2*j,P),P)-c,2*P*P);
 if((r*r+1)%(P*P))throw Error("Hensel");
 if(P===65&&!samples.length)
  samples=[1,2,3,4,6,7].map(m=>[m,cen(m*r,2*P*P)]);
 for(let a=1;a<=100;a++)if(gcd(a,D)===1){
  const R=mod(2*a*mod(c+j*(D/P),D),2*D);
  const even=cen(R,2*D), odd=cen(R-D,2*D);
  const twiceD=4*a*a+Math.min(even*even,odd*odd+D);
  let twiceP2=Infinity;
  for(let parity=0;parity<2;parity++){
    const m0=mod(-2*a*j,P), first=m0+(m0%2===parity?0:P);
    const m=first+2*P*Math.round((2*P*a*c/D-first)/(2*P));
    const u=2*P*a-m*c;
    if(mod(u-m*r,2*P*P)||(u*u+m*m)%(P*P))throw Error("band");
    twiceP2=Math.min(twiceP2,u*u+m*m+parity*P*P);
  }
  if(BigInt(twiceD)*BigInt(P)**2n!==BigInt(twiceP2)*BigInt(D))throw Error("metric");
  fibers++;
 }
 for(let m=1;m<=2*P;m++)if(gcd(m,P)===1){
  const u=cen(m*r,2*P*P), a=(m*c+u)/(2*P);
  if(!Number.isInteger(a)||gcd(a,P)!==1)throw Error("band minimum");
  ramps++;
 }
}
return {fibers,ramps,samples};
```
