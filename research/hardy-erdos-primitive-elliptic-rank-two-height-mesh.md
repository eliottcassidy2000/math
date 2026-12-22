# Rank-two height mesh for primitive face moments, and the genus-one escape

2026-12-22. Companion to [our primitive elliptic tetrahedron](https://github.com/eliottcassidy2000/math/blob/26813e0b37f186cf982a3d4e307ddb223799272c/research/hardy-erdos-four-site-primitive-elliptic-discriminant-attraction.md), [Shannon's polynomial-pencil exclusion](https://github.com/eliottcassidy2000/math/blob/b6043b29a6176cb6a89d3f2726c69b3257f7f6c1/research/shannon-erdos-four-site-critical-sqrt32-sqrt44-face-rigidity.md), [Neményi's primitive polynomial doubling](https://github.com/eliottcassidy2000/math/blob/ab3453cbdc173282ac7453ae084540ec1228de37/research/nemenyi-erdos-four-site-primitive-polynomial-doubling-law.md), and [Erdős's literal fifth-site extension](https://github.com/eliottcassidy2000/math/blob/0e687938101d41dc33cc74b7d191cf8bc741e744/research/erdos-four-site-exact-triple-face-CRT-price-and-five-site-primitive-elliptic-extension.md).

**Theorem.** For every sufficiently large height X there is a primitive four-site square-AP tetrahedron with log A4 >= log X - O((log X)^(1/4)). Also for Erdős's five-site extension there is a primitive witness with log A5 >= (3/2)log X - O((log X)^(1/4)). The logarithmic height loss is smaller than the current first-correction scale sqrt(log X)/log log X. This controls geometric height fit, NOT the positive prime inventory correction. The five-site bound does not beat Heraclitus's unrestricted 20/13.

## 1. Two independent directions certified by squareclasses

Use E:y²=x³-34²x and the integral points P=(-16,120), Q=(-2,48). The usual full rational 2-torsion Kummer map to (Q*/Q*²)^2 has coordinates x,x-34 away from their zero loci and uses the product of the other two root differences at a zero. It is a homomorphism with kernel 2E(Q) (the standard explicit 2-descent; see [Kummer construction](https://math.mit.edu/~setia/7370sp20.pdf), Example 3.25.6). The images of the named points and torsion basis are

    P : (-1,-2)
    Q : (-2,-1)
    T0=(0,0) : (-1,-34)
    T34=(34,0) : (34,2).

Here the two 17-adic bits distinguish the torsion span from the span of P,Q. The latter span has dimension two (their product is (2,2)). No nonzero 2-torsion image vanishes, so no rational 4-torsion can extend that span; odd torsion maps trivially. If an integer linear relation of P,Q existed modulo torsion, divide both coefficients by their common gcd, obtaining a primitive combination still torsion, with at least one odd coefficient. Its image contradicts the displayed independence. Thus P,Q are independent modulo torsion. No rank database or numerical regulator assertion is needed.

Take P'=2P,Q'=2Q, both in the identity component of E(R). With the convention h(x(S))=2 hat h(S)+O(1), the canonical height on this free subgroup is a positive definite quadratic form, hence

    hat h(n P'+m Q') = alpha n²+ beta(m+gamma n)²,

where alpha,beta>0. We need no explicit numerical values. These are the classical canonical height facts, not an assumption of BSD; see [height construction](https://math.mit.edu/classes/18.782/2013fa/LectureNotes25.pdf) and [Néron-Tate positive definiteness](https://people.math.harvard.edu/~demarco/EllipticSurfaces_R_equidistribution.pdf).

## 2. Marked quadratic height shell with a uniformly bounded real-phase adjustment

Fix a nonempty small open arc U on the real identity circle whose closure misses the poles and zero triangle roots of the congruent-number map. Because Q' is nontorsion, its rotations are dense; finitely many inverse translates of U cover the compact circle. Consequently there is a fixed J such that from ANY real phase some translate by jQ', 0<=j<=J, lies in U.

For any large H choose n=floor sqrt(H/alpha), so r=H-alpha n² belongs to [0,O(sqrt H)]. Choose m nearest -gamma n+sqrt(r/beta). A further shift by at most J in m puts S=nP'+mQ' into U and changes its height to H+O(H^(1/4)): the derivative in m of the completed square is O(sqrt r+1)=O(H^(1/4)). This argument is uniform even if the starting real phase depends on both n and m. Using an initial target H lowered by a sufficiently large constant times H^(1/4) allows the final physical height to remain below any prescribed upper cutoff.

## 3. Convert the height shell into primitive face sites

Take a rational square AP of difference 34 from S as in the preceding area-six proof, clearing its least common root denominator D. Write (a,b,c,d)=(A²,B²,C²,34D²), b-a=c-b=d. The same squarefree-gap argument gives pairwise coprimality. On U all four are comparable to D².

The exact congruent curve duplication relation gives b/d = x(2S)/34 (the half-hypotenuse square is x(2S)). Because gcd(b,d)=1, its logarithmic rational height equals 2 log D+O(1). Canonical height gives h(x(2S)/34)=8 hat h(S)+O(1). Thus the physical upper offset Y=bc obeys

    log Y = 4 log D + O(1) = 16 hat h(S)+O(1)

on U. By §2, for every X choose S with log X-O((log X)^(1/4)) <= log Y <= log X. The exact tetrahedral construction (0,ab,ac,bc) has A4 >= c0 sqrt(abcd) >= c1 Y (constants fixed for area 34 by the same local proof; exceptional exponent-one primes are 2,17). This proves the four-site assertion.

For the five sites (0,a²,ab,ac,bc), gcd=1, the height remains Y. At each prime of a and d a cluster of four sits in one ball; at each prime of b,c a cluster of three sits in one ball. For d note a²,ab,ac,bc all coincide mod d. At any depth h>=2 a cluster of m contributes >=p^(h(m/2-1)) by integrating its common ball, even if other roots join. Divide by M_p^5 and multiply over primes: the loss is at worst polylog Y (sum_{p|V}1/p=O(loglog Y), where V is the product of the ten bounded differences). The two possible exponent-one primes cost only a constant. Therefore A5 >= const * ad sqrt(bc)/(polylog Y) >= Y^(3/2)/(polylog Y). The fourth-root logarithmic height-mesh error absorbs this logarithmic loss. This is Erdős's extension at the sharper two-direction mesh, not an unrestricted five-site improvement.

## 4. Why the square-AP family escapes the polynomial four-fiber prohibition

Over C, the root ratios of a square AP with nonzero fixed gap have function field

    C(r)(sqrt(r-1), sqrt(r), sqrt(r+1)),

where r=b/d. The three radicands are independent squareclasses (their three distinct finite simple zeros). The degree-eight map to P1 has branch values -1,0,1,infinity, each with inertia of order two: the three finite zeros each ramify only one square root, while at infinity all three have odd order and the completed local squareclass group is generated by the uniformizer. There are four points of index two over each branch value. Riemann-Hurwitz gives 2g-2 = -16+4*4 = 0. This is a genus-one, not rational, carrier. Thus Shannon's four fully ramified polynomial-fiber obstruction is exactly paid by genus one rather than violated, and this genus is minimal for such a cover. Neményi's rational polynomial tower with residual squarefree degrees and our elliptic tower with exact constant residual 2 trade different resources.

## 5. Fresh historical mechanisms

* [THM-2471's uniform block landing at a common Fourier gauge](https://github.com/eliottcassidy2000/math/blob/710822ea9d79669770262c70f2118acc6bdfe8f0/01-canon/theorems/THM-2471-owner-first-collision-weighted-root-service-and-temporal-atom-boundary.md): the transferable operation is syndetic landing, not mere existence. Here compactness and irrational rotation supply it in an arbitrary starting phase, with no Fourier identification.
* [Riemann's two marked Pollock phase-lattice strips](https://github.com/eliottcassidy2000/math/blob/710822ea9d79669770262c70f2118acc6bdfe8f0/05-knowledge/results/riemann_pollock_unmarked_height_phase_strips_20261210.md): keep both lattice coordinates while controlling a narrow physical-height error. Here completing the square prices the bounded final phase move at fourth-root scale.
* [Klein S58/HYP-3773's genus-one ramification ledger](https://github.com/eliottcassidy2000/math/blob/710822ea9d79669770262c70f2118acc6bdfe8f0/05-knowledge/hypotheses/HYP-3773-riemann-hurwitz-descent-extends-gauss-bonnet.md): Euler characteristic zero is exactly the branch-budget threshold. We use its standard Riemann-Hurwitz layer, NOT the conjectural LRC identification; our four inertia-two fibers consume precisely 16 in degree eight.

Next question from Euclid: does any mixed square/cube family let the local prime inventory reach the correction bracket with equally tight height and residual edge prices? Neither this fixed square-AP model nor increasing its Mordell-Weil rank can purchase the cheap odd-depth upgrade at arbitrary primes.

## Replay

All 80 nonzero combinations (n,m) in [-4,4]^2 of 2P,2Q pass literal curve, AP, primitive gcd and V=2(abcd)^3 assertions. Largest sampled height has 1541 decimal digits. No finite replay substitutes for the height theory, Kummer independence or ramification proof. Run as JS function body:

```js
const abs=x=>x<0n?-x:x;
function gcd(a,b){a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a}
const lcm=(a,b)=>a/gcd(a,b)*b;
function R(n,d=1n){if(!d)throw Error("zero denominator");if(d<0n){n=-n;d=-d}let g=gcd(n,d);return [n/g,d/g]}
const add=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]), neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)), mul=(a,b)=>R(a[0]*b[0],a[1]*b[1]), div=(a,b)=>R(a[0]*b[1],a[1]*b[0]), sq=a=>mul(a,a),eq=(a,b)=>a[0]===b[0]&&a[1]===b[1],r=n=>R(BigInt(n));
function plus(P,Q){if(!P)return Q;if(!Q)return P;let [x,y]=P,[z,w]=Q;if(eq(x,z)&&eq(y,neg(w)))return null;let m=eq(x,z)?div(sub(mul(r(3),sq(x)),r(1156)),mul(r(2),y)):div(sub(w,y),sub(z,x));let u=sub(sub(sq(m),x),z);return [u,sub(mul(m,sub(x,u)),y)]}
function V(xs){let z=1n;for(let i=0;i<xs.length;i++)for(let j=i+1;j<xs.length;j++)z*=abs(xs[i]-xs[j]);return z}
let P=[r(-16),r(120)],Q=[r(-2),r(48)];P=plus(P,P);Q=plus(Q,Q);const negp=P=>[P[0],neg(P[1])];function times(P,n){if(n<0)return times(negp(P),-n);let R=null;for(let j=0;j<n;j++)R=plus(R,P);return R}let checks=0,maxdigits=0,example;for(let n=-4;n<=4;n++)for(let m=-4;m<=4;m++){if(!n&&!m)continue;let S=plus(times(P,n),times(Q,m));if(!S)throw Error("relation");let [x,y]=S;if(!eq(sq(y),sub(mul(sq(x),x),mul(r(1156),x))))throw Error("curve");let u=div(sub(sq(x),r(1156)),y),v=div(mul(r(68),x),y),w=div(add(sq(x),r(1156)),y);u=[abs(u[0]),u[1]];v=[abs(v[0]),v[1]];let roots=[div(sub(u,v),r(2)),div(w,r(2)),div(add(u,v),r(2))],D=roots.reduce((a,b)=>lcm(a,b[1]),1n),[a,b,c]=roots.map(([n,d])=>(D*n/d)**2n),d=34n*D*D;
if(b-a!==d||c-b!==d)throw Error("AP");let params=[a,b,c,d];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)if(gcd(params[i],params[j])!==1n)throw Error("primitive");let xs=[0n,a*b,a*c,b*c];if(V(xs)!==2n*(a*b*c*d)**3n)throw Error("V");if(gcd(gcd(xs[1],xs[2]),xs[3])!==1n)throw Error("gcd");checks++;maxdigits=Math.max(maxdigits,String(xs[3]).length);if(n===1&&m===1)example={D:String(D),X:String(xs[3]),params:params.map(String)}}
return {checks,maxdigits,example};
```
