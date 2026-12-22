# Four-site critical attraction: the primitive elliptic tetrahedron saturates the discriminant scale

2026-12-22. Extends [Heraclitus's three-site critical moment](https://github.com/eliottcassidy2000/math/blob/deab7253089429f9c629d4569b3b25c2365cce6d/research/heraclitus-erdos-three-site-critical-powerful-attraction-sqrt22.md). Same local weight w_p(j)=1 for j=0,1 and p^(j/2) for j>=2, M_p=E w_p(v_p(x))=1+1/p+1/p^(3/2)-1/p². For distinct offsets 0=t0<t1<t2<t3<=X put

    A4(t)=product_p E[product_i w_p(v_p(x+t_i))]/M_p^4,
    V=product_{i<j}(t_j-t_i), G=gcd(t1,t2,t3).

All moments are finite and the Euler product converges: outside the finite pair-collision primes, at most one weight can differ from 1, giving (1+4(M_p-1))/M_p^4=1+O(p^-2).

**Theorem.** Uniformly in the four offsets, A4 <= V^(1/6) X^o(1) <= X^(1+o(1)). The full maximum has log A4 / log X -> 1. More surprisingly, the maximum restricted to G=1 has limsup of this same ratio equal to 1. In fact there exist primitive quadruples with A4 >= c X for an absolute c>0, along an unbounded sequence of heights X. Unlike the three-site common-gcd inventory, four sites can earn the complete power-scale attraction with no common trunk at all. The next correction term and an all-X primitive lower bound remain open.

## 1. Exact leading-exponent label from the tetrahedral face tree

For each p write h=v_p(G), K=max_{i<j} v_p(t_j-t_i). Let T_i=gcd of all three differences within the triple obtained by omitting vertex i, divided by G. The four T_i are pairwise coprime: two distinct triple faces share two vertices, and their union connects all four, so a prime common to their reduced gcds would divide every reduced difference, contrary to G. Put delta=max_i v_p(T_i).

For x in Z_p outside the four roots, t=max_i v_p(x+t_i), c_j=number of these four valuations >=j. The valuation contribution at depth t, if the exceptional low weights 0,1 are overestimated by p^(j/2), is

    E(x)=sum_{j=1}^t (c_j/2-1).

All four are together for the first h levels on the path to any root; after that, at most one triple component can exist until h+delta. A pair contributes zero and a singleton contributes -1/2. Thus E(x)<=h+delta/2. This is the exact maximum of the overestimated exponent over truncated root paths (stop at the last triple or common-four level). It is not a claim that the p-adic integral is exactly its largest term. Also c/2-1 <= binom(c,2)/6 for c=1,2,3,4, with equality exactly at 3 and 4. Summing along the path gives E(x)<=v_p(V)/6. In fact

    V = G^6 (T0 T1 T2 T3)^3 R,

with integral R>=1, by pairwise coprimality, counting the three edges in each face. The slack consists exactly of pair-only valuation levels after removing the full common and triple levels.

The set with maximal valuation exactly t has measure at most 4p^-t for t>=1. Stratify the integrand by t, upper-bounding its weight by the largest possible p^(sum valuations /2). For 1<=t<=K each stratum costs at most 4p^(h+delta/2), and beyond K only one coordinate can continue, giving a geometrically decaying factor p^(-(t-K)/2). Including t=0 gives

    J_p <= (1+4K+4/(sqrt(p)-1)) p^(h+delta/2).

For p not dividing V the normalized local factor <=1 by disjointness and the binomial theorem. On the remaining primes the product of prefactors is V^o(1): it is bounded by a fixed power of the divisor count tau(V), since K<=v_p(V) and K>=1. The ordinary divisor bound tau(n)=n^o(1) suffices. Consequently

    A4 <= G sqrt(T0 T1 T2 T3) X^o(1) = (V/R)^(1/6) X^o(1).

This also gives a necessary stability test: near power-scale equality requires near-maximal Vandermonde height and subpower R; in particular, if A4 >= X^(1-epsilon), then all six distances >= X^(1-6epsilon-o(1)) and R <= X^(6epsilon+o(1)). It does NOT require G near X.

A simple all-X lower bound for the unrestricted maximum uses g a power of 2 with X/6<g<=X/3 and offsets 0,g,2g,3g. In the common 2-adic ball of depth v2(g)>=2 the product is >=g² and the measure is 1/g. Other local factors have a universal positive product lower bound: expanding the product of nonnegative increments w_p-1 gives J_p>=1+4(M_p-1). Thus A4>=c'g, proving the full leading exponent.

## 2. Exact primitive construction from one elliptic curve

Take positive rational squares in AP with common difference 6. Clear the least common denominator D of their roots, not of the squares:

    a=A², b=B², c=C², d=6D²,
    b-a=c-b=d, gcd(A,B,C,D)=1.

These four positive integers a,b,c,d are pairwise coprime. Indeed a prime shared by neighboring roots must divide D by squarefreeness of 6, then all roots, impossible. A prime shared by outer roots must divide 2d; the sole extra candidate 2 then also divides the middle root by A²+C²=2B², reducing to the previous case. A prime shared by any root and d divides all roots and then D by the same argument. Consequently

    (t0,t1,t2,t3) = (0,ab,ac,bc),  X=bc,
    G=1,  V=2(abcd)^3,  R=2.

The six edge magnitudes are ab,ac,bc,ad,2bd,cd. Each of a,b,c labels a triple through zero; d labels the triple away from zero. The four face gcds T_i are exactly a,b,c,d in that corresponding order (up to permutation): e.g. the 0,ab,ac face has gcd a, and the nonzero face has gcd d*gcd(a,2b,c)=d. This supplies a literal K4 face/edge incidence, not just matching cardinality.

At any prime dividing abcd with h'=v_p(abcd)>=2, the three marked roots share a ball of depth h'; the fourth is outside even modulo p. Thus J_p>=p^(h'/2). At p>=5, the three children at depth h'+1 are distinct by the six-edge list, and all other children in that ball contribute exactly the h' weight. Using just a lower bound for each occupied child gives

    J_p >= p^(h'/2) (1+3/sqrt(p)-3/p).

For sufficiently large p this bracket exceeds M_p^4, so the normalized factor costs no deficit against p^(h'/2). The remaining finite set of small primes costs only a bounded constant; exponents 1 in abcd occur only at 2,3, whose possible missing factor is constant as well. Primes outside abcd have the universal positive product lower bound from §1. Therefore A4>=c0 sqrt(abcd), uniformly over all these primitive APs.

For an arbitrarily large sequence with all a,b,c,d comparable to D², use the elliptic curve E:y²=x³-36x and P=(12,36). Twice P has x=25/4, so P is nontorsion by [Nagell–Lutz](https://math.mit.edu/~poonen/papers/elliptic.pdf). It lies on the identity component of the real elliptic curve, a circle group. Its multiples are dense in that component, so infinitely many lie in a compact positive arc sufficiently near P, away from poles and vanishing triangle legs or differences. The formulas

    u=|(x²-36)/y|, v=|12x/y|, w=|(x²+36)/y|,
    ((u-v)/2)^2, (w/2)^2, ((u+v)/2)^2

give a rational square AP of difference 6 (because uv=12 and u²+v²=w²). On the chosen arc all roots' absolute values are bounded above and below by positive constants. Each fixed AP has only finitely many point preimages, as the nonconstant rational functions defining it have finite fibers. Hence D is unbounded along these multiples: bounded denominators and bounded real numerators yield only finitely many APs. This is the classical congruent-number correspondence, already audited in Session57. It gives a,b,c,d ~ D² in the sense of two-sided constant bounds, so sqrt(abcd) ~ D⁴ ~ X. This proves the primitive subsequence claim.

For orientation: P gives (a,b,c,d)=(1,25,49,24) and offsets (0,25,49,1225). The double gives (1324801,1442401,1560001,117600), G=1 and X=2250147002401. The construction is not a pointwise estimate on powerful parts of actual integers and does not solve either #367 or #935.

## 3. Three older, now operational mechanisms

* [Session57 fixed-gap square centers and doubled elliptic x](https://github.com/eliottcassidy2000/math/blob/76236d00129facae0513723c9c020802aa69c62d/05-knowledge/results/session57_square_sum_magic_paths_20261025/congruent-curve/PROOF.md): use a single area-six triangle rather than the unresolved simultaneous nine-square test, retain common denominator, and take half-side sums.
* [Session242 primitive content and gap-five descent](https://github.com/eliottcassidy2000/math/blob/76236d00129facae0513723c9c020802aa69c62d/05-knowledge/results/session242_congruent_descent_20261110/README.md): content removal must preserve the physical predicate. Here it is proved from the least common root denominator and squarefree area; no hypothetical primitive tournament graft is used.
* [THM-2758 quartic pair sums and six-edge discriminant](https://github.com/eliottcassidy2000/math/blob/76236d00129facae0513723c9c020802aa69c62d/01-canon/theorems/THM-2758-quartic-pair-sum-sextic-resolvent-pullback-and-discriminant-square.md): keep all six edges instead of only one matching quotient. The three opposite edge products here are ab*cd, ac*2bd, bc*ad = abcd,2abcd,abcd. The discriminant budget is split exactly into three copies of abcd and a single dyadic seam. This uses that older edge-complement operation literally, not its Keller conclusion.

## 4. Replay

Exact rational arithmetic verifies 24 multiples of P, all AP/gcd and discriminant identities. 1,140 small offset quadruples and 4,560 local prime boards (p=2,3,5,7), including 441,372 capped valuation-class checks, independently verify the exponent inequality. The replay is finite verification, not the all-depth proof. Run the following as a JS function body.

```js
const abs=x=>x<0n?-x:x;
function gcd(a,b){a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a}
const lcm=(a,b)=>a/gcd(a,b)*b;
function R(n,d=1n){if(!d)throw Error("zero denominator");if(d<0n){n=-n;d=-d}let g=gcd(n,d);return [n/g,d/g]}
const add=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]), neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)), mul=(a,b)=>R(a[0]*b[0],a[1]*b[1]), div=(a,b)=>R(a[0]*b[1],a[1]*b[0]), sq=a=>mul(a,a),eq=(a,b)=>a[0]===b[0]&&a[1]===b[1],r=n=>R(BigInt(n));
function plus(P,Q){if(!P)return Q;if(!Q)return P;let [x,y]=P,[z,w]=Q;if(eq(x,z)&&eq(y,neg(w)))return null;let m=eq(x,z)?div(sub(mul(r(3),sq(x)),r(36)),mul(r(2),y)):div(sub(w,y),sub(z,x));let u=sub(sub(sq(m),x),z);return [u,sub(mul(m,sub(x,u)),y)]}
function V(xs){let z=1n;for(let i=0;i<xs.length;i++)for(let j=i+1;j<xs.length;j++)z*=abs(xs[i]-xs[j]);return z}
let P=[r(12),r(36)],Q=null,samples=[];
for(let n=1;n<=24;n++){Q=plus(Q,P);let [x,y]=Q,U=div(sub(sq(x),r(36)),y),W=div(mul(r(12),x),y),H=div(add(sq(x),r(36)),y);U=[abs(U[0]),U[1]];W=[abs(W[0]),W[1]];H=[abs(H[0]),H[1]];
let roots=[div(sub(U,W),r(2)),div(H,r(2)),div(add(U,W),r(2))],D=roots.reduce((a,b)=>lcm(a,b[1]),1n),[a,b,c]=roots.map(([n,d])=>(D*n/d)**2n),d=6n*D*D;
if(b-a!==d||c-b!==d)throw Error("AP");let params=[a,b,c,d];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)if(gcd(params[i],params[j])!==1n)throw Error("primitive");
let xs=[0n,a*b,a*c,b*c];if(V(xs)!==2n*(a*b*c*d)**3n)throw Error("V");if(gcd(gcd(xs[1],xs[2]),xs[3])!==1n)throw Error("gcd");
samples.push({n,Ddigits:String(D).length,Xdigits:String(xs[3]).length,...(n<=3?{D:String(D),params:params.map(String),xs:xs.map(String)}:{})});}
function vp(n,p){let k=0;while(n%p===0n){n/=p;k++}return k}
let boards=0,local=0,checks=0;for(let i=1;i<=18;i++)for(let j=i+1;j<=19;j++)for(let k=j+1;k<=20;k++){let xs=[0n,BigInt(i),BigInt(j),BigInt(k)],vv=V(xs);boards++;for(let p of [2n,3n,5n,7n]){let K=0;for(let a=0;a<4;a++)for(let b=a+1;b<4;b++)K=Math.max(K,vp(xs[b]-xs[a],p));let e=vp(vv,p),mod=p**BigInt(K+2);for(let x=0n;x<mod;x++){let vals=xs.map(a=>{let z=x+a,v=0;while(v<K+2&&z%p===0n){z/=p;v++}return v}),t=Math.max(...vals);if(3*(vals.reduce((a,b)=>a+b,0)-2*t)>e)throw Error("budget");checks++}local++;}}
return {boards,local,checks,samples};
```

Next: optimize the sqrt(log X)/log log X correction among primitive and imprimitive tetrahedra, including possible tradeoff between the elliptic face inventory and the fully shared common trunk. No claim that the primitive construction attains the best correction.
