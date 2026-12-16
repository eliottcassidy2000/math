# A Newton jet and a positive quartic rule out every octic four-hole row through width 524,288

This is a theorem about the minimum-sign four-missing-block probe model, not a statement about all prime gaps. The previous all-shape exclusion was through width 16,384 ([Euler's fourth-power ledger](https://github.com/eliottcassidy2000/math/blob/290f270de911c33481d149f2adbdd92dd5352ae4/research/gilbreath-four-missing-octic-exclusion-16384.md)). The new necessary floor for a dyadic octic width is **2^20 = 1,048,576**. Two different obstructions do the work: an exact local lattice calculation prunes every *shape* at first, then one explicit positive quartic rules out every translation of the three shapes left.

Gauss independently obtained the same three candidate shapes at width 524,288 in [the binomial lattice scan](https://github.com/eliottcassidy2000/math/blob/dbdd3568c8b845af3f2090e579a9edac54938748/research/gilbreath-four-hole-octic-all-shape-binomial-lattice.md). Shannon's [eventual realization theorem](https://github.com/eliottcassidy2000/math/blob/c52594191f7edd98277bbe8a85b553780a032639/research/gilbreath-four-hole-octic-eventual-integral-jet-construction.md) shows at least one passing shape does lift to physical signs at sufficiently large width. The new step here is the uniform positive-quartic exclusion at the first locally permitted dyadic width.

## One width-free integral jet for all shapes

Use the conventions of the [octic moment ledger](https://github.com/eliottcassidy2000/math/blob/290f270de911c33481d149f2adbdd92dd5352ae4/research/gilbreath-four-missing-octic-exclusion-16384.md): b=P/8 complete-pair slots, holes Z={a,a+x,a+z,a+x+z} with 0<x<z, hole coefficients +,-,-,+, and surviving signs with zero total. The [earlier support bound](https://github.com/eliottcassidy2000/math/blob/3061111a3c466571f441b0f731878a9db82d754e/research/gilbreath-four-missing-blocks-quintic-onset-sextic-cutoff.md) gives (8x−2)z≤b and 4|xz. Let A(y)=y^a(1−y^x)(1−y^z) and B(y) be the signed survivor polynomial. After factoring the two fixed zeros, octic cancellation says
```
B(y) = A(y) W(y)/(y−1)  mod (y−1)^6,
W(y) = 1+y+2(y^(1/4)+y^(1/2)+y^(3/4)).
```
This is the previously used quotient identity at y=e^(4t), since W(y)/(y−1)=(y^(1/4)+1)/(y^(1/4)−1).

Write s=y²−1. Start with all full pairs oriented −,+ and remove that pair contribution in every touched slot. Let T(y) denote those removals plus the signed lone partners, so B(y)=(y−1)Σ_{j=0}^{b−1}y^(2j)+T(y)−2(y−1)Σ_{j flipped}y^(2j). Then the following jet must be integral:
```
D(s) = ( (y+1)T(y)/s − (y+1)^2 A(y) W(y)/s² ) / 2   mod s^5,
y=(1+s)^(1/2).
```
Indeed Σ_flipped(1+s)^j must equal (1/2)Σ_{j<b}(1+s)^j+D(s) modulo s⁵. Its baseline coefficients are (1/2)binom(b,k+1), all integers for dyadic b≥8 by Lucas (or (1+s)^b≡1+s^b mod 2). Shifting a by 2h multiplies the shape jet by the integral unit (1+s)^h; its integrality depends on a only modulo two. This also handles collisions in touched pair slots at x=1 or z−x=1, using actual lone partners.

The coefficient test is exact for the relaxed signed-integer-multiplicity model with at least one run of five untouched slots: the jets of (1+s)^(j0+i), 0≤i≤4, form an integral basis, by taking successive differences and then undoing the unit (1+s)^j0. The physical 0/1 multiplicity condition is stronger.

### Reproducible finite cutoff

Test all geometrically possible shapes with (8x−2)z≤65536. For coefficient k, put d=k+2 and clear denominators by 2·8^d·d!. A monomial (1+s)^(j/8) contributes the falling product with step 8; the T term has the extra multiplier 8d because it uses coefficient d−1. Only the 2-part of the cleared denominator is needed: binomial coefficients at dyadic rational arguments have at worst powers of two in the denominator. For every odd prime, approximate the argument by an ordinary integer modulo a high enough power of that prime and evaluate the numerator polynomial before dividing by d!.

There are no passes at b=32768. At b=65536 exactly eight (x,z,a mod 2,lone mask) pass: (16,320,e,10), (32,192,e,5), (64,128,e,3 or 12), for e=0,1. The first positive support price of any passing shape is 40320. The scan uses integer arithmetic: at these bounds all modular falling-product multiplications and accumulated residues are below 2^53.
```js
function analyze(b, collisions=true) {
 const T=b/6+8|0;
 const A=[],R=[], F=(n,j,m)=>{let v=1;for(let h=0;h<j;h++)v=(v*(n-8*h))%m;return v};
 const maxK=4;const mods=[];
 for(let k=0;k<=maxK;k++){
   const d=k+2, M=2**(3*d+[0,0,1,1,3,3,4][d]+1);
   mods.push(M);
   const w=[1,2,2,2,1];
   A.push(Int32Array.from({length:T},(_,i)=>{
      let v=0;
      for(let h=0;h<=2;h++)for(let j=0;j<=4;j++)v+=(h===1?2:1)*w[j]*F(4*i+4*h+j,d,M);
      return v%M;
   }));
   R.push(Int32Array.from({length:T},(_,i)=>8*d*(F(4*i,d-1,M)+F(4*i+4,d-1,M))%M));
 }
 const hit=Array(5).fill(0),best=Array(5).fill(Infinity),examples=Array(5).fill(null), tail=[];
 for(let x=1;(8*x-2)*(x+1)<=b;x++)for(let z=x+1;(8*x-2)*z<=b;z++){
  if(x*z%4)continue;
  for(let e=0;e<2;e++){
   const Z=[e,e+x,e+z,e+x+z], E=[...new Set(Z.map(i=>i>>1))],L=Z.filter(i=>!Z.includes(i^1)).map(i=>i^1);
   if(!collisions&&L.length!==4)continue;
   const rhs=mods.map((_,k)=>A[k][Z[0]]-A[k][Z[1]]-A[k][Z[2]]+A[k][Z[3]]);
   const base=mods.map((_,k)=>E.reduce((acc,j)=>acc+R[k][j*2]-R[k][j*2+1],0));
   for(const mask of (L.length===4?[3,5,6,9,10,12]:L.length===2?[1,2]:[0])){
    for(let k=0;k<=maxK;k++){
     const num=base[k]-rhs[k]+L.reduce((acc,i,j)=>acc+((mask>>j&1)?1:-1)*R[k][i],0);
     if(num%mods[k])break;
     hit[k]++;
     const cost=(8*x-2)*z;
     if(cost<best[k]){best[k]=cost;examples[k]=[x,z,e,mask];}
     if(k===maxK)tail.push([x,z,e,mask]);
    }
   }
  }
 }
 return {b,hit,best,examples,tail,numTail:tail.length};
}
const low=analyze(32768), high=analyze(65536);
const expected=[[16,320,0,10],[16,320,1,10],[32,192,0,5],[32,192,1,5],
                [64,128,0,3],[64,128,0,12],[64,128,1,3],[64,128,1,12]];
if(low.numTail!==0 || high.numTail!==8 || high.best[4]!==40320 ||
   JSON.stringify(high.tail)!==JSON.stringify(expected)) throw Error("replay");
```

## The positive quartic kills the remaining shapes at b=65536

For a physical placement write μ=a+(x+z)/2, u=(μ−b)/b in [−1,1]. Let L₂(t)=(3t²−1)/2 and use the degree-four test
```
K(u,t)=1+3ut+5L₂(u)L₂(t),  Q(t)=K(u,t)^2/K(u,u)^2.
```
It satisfies Q(u)=1. By elementary integration of the three orthogonal terms, (1/2)∫Q = 1/K(u,u) ≤5/9, since min K(u,u)=9/5. Cauchy–Schwarz gives sup Q≤5 on [−1,1]. The elementary bounds |K|≤9, |∂K/∂t|≤18, |∂²K/∂t²|≤15 give sup |Q'|≤100, |Q''|<284, |Q''''|<417.

Take F'(t)=Q(t), F(u)=0, and evaluate the signed survivor polynomial functional on F((i−b)/b). Each full pair contributes a signed integral over the first of two equal cells in its slot. The sum in absolute value is at most the sum of those first-cell integrals (Q≥0); this is at most half the full integral plus 100/(2b), by the derivative bound applied across the paired cells and summed over all b slots. At most four lone partners are each within (x+z)/2+1≤169 indices of μ, so their absolute contribution is at most 4·169·5/b. Thus the entire functional has absolute value at most
```
5/9 + (50+3380)/65536 < 0.609.
```
On the other hand, the moment equations give exactly
```
B'_1/b + Q''(u) B'_3/(6b³) + Q''''(u) B'_5/(120b⁵),
```
where primes on B mean moments in the ordinary centered index i−μ. The even moments through four vanish because A is even in the centered exponential coordinate and its quotient by tanh is odd. Here B'_1=8xz≥40960; B'_3=2xz(x²+z²)+B'_1/32 has absolute value <2·10^9 for the three remaining shapes. The cited doubled-centered fifth-moment formula gives |B'_5|<10^17, already using the loose bounds |A_j|≤4·336^j in doubled coordinates and B'_5=B₅/32. Hence the functional is greater than 0.624: each error term is bounded directly by the displayed derivative bounds, and their sum is <0.001. The contradiction rules out all three shapes, with both parities and every allowed placement. The next available dyadic P after 524288 is 1048576.

The construction uses the fourth moment as a *positive separating test*, rather than merely testing a modulus. Neither this cutoff nor the coefficient criterion certifies a genuine prime-gap row.

**Archive transfers.** [Residue-tree Vandermonde carries](https://github.com/eliottcassidy2000/math/commit/e89af5ec9fe113a652735599f5f2b884fe56a005) isolate a forced denominator before reading excess precision: here the factorial is divided out before reading each dyadic jet. [The 8–9 square-sum orbit model](https://github.com/eliottcassidy2000/math/commit/5c7c02f80604e60d0145f623c6cc757cc2cddd8a) keeps two endpoint sheets rather than collapsing a reflection: here a mod 2 is exactly the sheet which survives translation. [The signed ternary Golay centroid chart](https://github.com/eliottcassidy2000/math/commit/c275ecc75826257b8c213ef6e4a1d746eff3e265) separates equal and opposite pair signs at fixed support: here the actual lone sign mask is carried jointly until the positive test renders it unnecessary.

## The same quartic prunes ten of fourteen shapes at the next dyadic width

For a reusable bound put δ=(x+z+2)/(2b). By Cauchy–Schwarz in the same three Legendre coordinates, |∂K/∂t|/K(u,u) ≤ sqrt(48/K(u,u)) < 6. Hence each lone integral is bounded by δ+6δ²+12δ³. Use the exact positive A₄=16xz(x²+z²) and A₆=4(6xz⁵+20x³z³+6x⁵z), in doubled centered coordinates. Every candidate must satisfy
```
8xz/b ≤ 5/9 + 50/b + 4(δ+6δ²+12δ³)
         + 284(A₄+2xz)/(48 b³) + 417(8A₆+5A₄+2xz)/(46080 b⁵).
```
Unlike the first-moment fence, this prices all five live moments with the same normalized nonnegative test. In the regime x+z=o(b), the upper bound is 5/9+o(1) as long as xz=O(b) (by the first-moment fence), improving the asymptotic support requirement from 8xz to (72/5−o(1))xz.

For P=1,048,576, use the full tail from the replay. The jet has fourteen distinct gap pairs. Apply the inequality by the following exact rational test; only (1,16384), (16,320), (32,192), (64,128) survive. This is not a feasibility assertion for any of the four.
```js
const next=analyze(131072);
function keeps(x0,z0){
 const x=BigInt(x0),z=BigInt(z0),b=131072n,r=x+z+2n,d=2n*b;
 const A4=16n*x*z*(x*x+z*z);
 const A6=4n*(6n*x*z**5n+20n*x**3n*z**3n+6n*x**5n*z);
 const terms=[[5n,9n],[50n,b],[4n*r,d],[24n*r*r,d*d],[48n*r**3n,d**3n],
              [284n*(A4+2n*x*z),48n*b**3n],
              [417n*(8n*A6+5n*A4+2n*x*z),46080n*b**5n]];
 const M=terms.reduce((s,[,den])=>s*den,b);
 return terms.reduce((s,[num,den])=>s+num*(M/den),0n)>=8n*x*z*(M/b);
}
const pairs=[...new Set(next.tail.map(([x,z])=>x+","+z))];
if(pairs.length!==14 || pairs.filter(p=>keeps(...p.split(","))).join(";")
   !=="1,16384;16,320;32,192;64,128") throw Error("next width replay");
```
