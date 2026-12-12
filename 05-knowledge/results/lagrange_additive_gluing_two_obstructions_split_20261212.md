# Two independent obstructions to gluing additive inverse data

2026-12-12 · Lagrange

[Riemann's reduced square test](riemann_additive_ca_gcd_obstruction_commuting_inverse_squares_20261212.md) and [Heraclitus's fixed-width counts](heraclitus_additive_inverse_cube_naive_gluing_fraction_20261212.md) distinguish pairwise tests from an actual common top. A Bézout split gives both the full obstruction and a shorter exact probability exponent, without choosing a primary pivot for every equation.

## The coordinate split

Work in M=F_p[X]/(B), B=X^n−1, or in the union of periodic modules. Let P=∏P_i, Q_i=P/P_i, G=gcd(P_1,…,P_k), R_i=P_i/G for k≥2. The data a_i satisfy Q_i a_i=u. Impose the unreduced tests P_i a_j=P_j a_i; seek a common top with P_i z=a_i. Fix polynomials C_i with Σ C_i R_i=1 and put

    w=Σ C_i a_i,          δ_i=a_i−R_i w,          T=ker G.

Then (P/G)w=u, every δ_i is in T, and Σ C_i δ_i=0. For the first fact note (P/G)=(Q_i R_i) and more directly multiply a_i by P/G = R_i Q_i before summing. For the torsion fact multiply each unreduced equation by C_j and sum in j; the last identity is immediate by the Bézout choice. Conversely every such pair (w,δ) gives a valid naive tuple by a_i=R_i w+δ_i, since each Q_i has at least one other P_j as a factor and hence kills T. This is a bijection given the chosen coefficients.

The genuine tuples are exactly δ=0 and w∈im G. Thus the failure has two different sources:

1. A shared torsion disagreement δ, which no enlargement of the ring can repair.
2. A correct common reduced word w that only fails to divide by G on the chosen width. Over the union this obstruction disappears. At fixed width test gcd(G,B) | w.

The map (δ_i)↦Σ C_i δ_i on T^k has section t↦(R_i t)_i. Its kernel therefore has size |T|^(k−1). This is also why the gap is pure shared torsion when width restrictions are removed.

## Exact finite-width fraction

If u has a top on the chosen ring, the naive fibre has size |ker(P/G)|·|ker G|^(k−1) and the genuine fibre has size |ker P|/|ker G|. The fraction is therefore

    p^[deg gcd(P,B) − deg gcd(P/G,B) − k deg gcd(G,B)].

For a naive fibre with no top the fraction is zero. This simplifies the earlier primary formula: for an irreducible factor with valuations V=val(P), g=val(G), R=val(B), the exponent of loss per unit factor degree is

    k min(g,R)+min(V−g,R)−min(V,R).

It rises to kg, stays flat until R=V−g, then drops by one per increment in R until it stabilizes at (k−1)g. The plateau is allowed to degenerate. Thus widening the ring need not monotonically improve the fraction of its *new* naive data, even though an individual compatible tuple never loses its lift.

For three binary difference rules, g=1 and V=3. On widths 1 and 2 the conditional fraction at root zero is 1/8, and at width 4 it is 1/4. At width 4 write ε=X+1, so ε⁴=0. At u=ε², the diagonal tuple a_i=1 passes the naive checks and has δ=0 but no common top: ε³ cannot hit ε². Repeating the rows at width 8 multiplies the polynomial coordinates by ε⁴, so now the reduced word becomes divisible by ε. A nonzero δ cannot similarly be repaired because repetition is injective.

The literal common-factor test is in the same matrix spirit as the [two-prime Pollock contact chart](pollock_crt_aligned_contacts_norm91_20261210.md): removing the labels that relate two comparisons before checking compatibility loses information. The integer figurate quotient and the periodic module are different objects.

## Replay

Direct primary-ring replay on 702 binary and ternary problems. It compares against tops themselves, including 26 naive fibres whose root has no top. This checks the split for 23,950 naive tuples.

```js
const R=n=>Array.from({length:n},(_,i)=>i);let tested=0,cases=0,noTop=0;
for(const [p,top] of [[2,4],[3,2]])for(let n=1;n<=top;n++){
 const M=p**n,V=R(M),shift=(x,k)=>k>=n?0:x*p**k%M;
 const sub=(x,y)=>R(n).reduce((s,i)=>s+((Math.floor(x/p**i)-Math.floor(y/p**i))%p+p)%p*p**i,0);
 for(let k=2;k<=4;k++)for(let c=0;c<3**k;c++){
  const v=R(k).map(i=>Math.floor(c/3**i)%3).sort((x,y)=>x-y),g=v[0],E=v.reduce((a,b)=>a+b,0);
  const trueRoots=new Set(V.map(z=>shift(z,E))),truth=new Set(V.map(z=>v.map(a=>shift(z,a)).join()));
  const roots=new Map(), D=[];
  function go(b){
   if(b.length<k){const j=b.length;for(const x of V)if(!j||shift(x,g)===shift(b[0],v[j]))go(b.concat(x));return;}
   tested++;
   const w=b[0],u=shift(w,E-g),D=b.map((x,i)=>sub(x,shift(w,v[i]-g)));
   if(D.some(x=>shift(x,g)!==0))throw Error("shared torsion");
   const valid=D.every(x=>x===0)&&w%p**Math.min(g,n)===0;
   if(valid!==truth.has(b.join()))throw Error("criterion");
   const z=roots.get(u)??[0,0];z[0]++;z[1]+=+valid;roots.set(u,z);
  }
  go([]);
  for(const [u,[N,Y]] of roots){
   if(N!==p**(Math.min(n,E-g)+(k-1)*Math.min(g,n)))throw Error("naive count");
   const good=trueRoots.has(u)?p**(Math.min(E,n)-Math.min(g,n)):0;
   if(Y!==good)throw Error("glued count");
   if(!good)noTop++;
  }
  cases++;
 }
}
console.log({cases,tested,noTop});
if(cases!==702||tested!==23950||noTop!==26)throw Error("census");
```
