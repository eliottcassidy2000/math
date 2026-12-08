# 5, 11, 15, 33: one norm square, one triangle step, and several different transports

## 1. Exact four-way identification in the old level-11 Frobenius

Take E=X_1(11) with model y²+y=x³−x², reduce at 3. The point count over F₃ is 5 (four affine points and infinity); hence Frobenius π has π²+π+3=0 and trace −1. The order Z[π] is maximal, of discriminant −11, and π is ordinary. Let V=conj(π)=−1−π be Verschiebung. It is separable of degree 3. Set d=1+2π, so d²=−11. All maps in the square are separable: π has zero differential; V has unit differential −1; 1−π and d both have differential 1.
  ker(1−π) : order 5        ker(d) : order 11
  ker(V(1−π)) : order 15    ker(Vd) : order 33.
These are the degree/norm identities N(1−π)=5, N(d)=11, N(V)=3. Coprime kernels split, so the lower kernels are products of the upper kernels with ker V of order 3. On ker V, π acts as −1; on ker(1−π), π acts trivially; on ker d, π acts as −1/2=5 mod 11, of order 5. Thus the four full geometric Frobenius cycle decompositions are
  5 : five fixed;
  11: one fixed plus two 5-cycles;
  15: five fixed plus five 2-cycles;
  33: one fixed, one 2-cycle, two 5-cycles, and two 10-cycles.
In particular 15 and 33 refer here to finite-field group kernels, not rational torsion types over Q.

There are two physically different 15s from the same E. V(1−π)=π²−1 gives E(F₉) of order 15 with the cycles above. But π²+π+1=−2 gives E(F₂₇)=E(F₃)×E[2] of order 20; the 15 points outside E(F₃) are five triples, since π on E[2] satisfies x²+x+1 and has no nonzero fixed point. Same 5×3 carrier, different permutation on the three-position slot. The trace at exponent five is −31, yielding #E(F₂₄₃)=275=25·11. On full E[11], π=5I+N with N²=0 and N≠0: the polynomial discriminant vanishes and d has geometric kernel size 11, not 121. Thus the single line returns at 5, but the full 11-torsion first returns at 55.

## 2. The same arithmetic at modular level 33, with an exact sign

The level-11 form f has a₃=−1. At level 33 the oldspace f(q),f(q³) has U₃ matrix [[−1,1],[−3,0]] and characteristic polynomial X²+X+3. It also has an independent one-dimensional trivial-character newspace, not a copy of the old action.

Even stronger, the distinct CM form 33.2.d.a with character chi_33 and CM field Q(sqrt(−11)) uses all four numbers as *coefficient indices*. Choose sqrt(−11)=d with positive imaginary part and π=(−1+d)/2. This embedding has a₃=−π, a₅=d, a₁₁=−d, and therefore
  (a₅,a₁₁,a₁₅,a₃₃)=(d,−d,−πd,πd).
The exact value of a₃ is the displayed quadratic generator; a₅,a₁₁ follow from the real part zero and position in the integral coefficient ring (or the CM character formula), and Hecke multiplicativity gives 15 and 33. In particular a₁₅=−a₃₃, Tr(a₁₅)=11, N(a₁₅)=33. Also −π is a signed old U₃ eigenvalue, not π itself. This is a coefficient coincidence explained by CM and matching local eigenvalues; it is not equality of the old and new modular forms.

## 3. The rectangle is one literal step in the Pythagorean tree

Keep the factor-difference rail u=m−n=3. Writing v=m+n, the odd leg is uv. The Berggren A move sends v↦v+2u, so it sends v=5→11 and simultaneously the leg 15→33:
  (m,n)=(4,1)→(7,4),
  (15,8,17)→(33,56,65).
These are the C and CA words from the base 3,4,5. The hypotenuse 65 is also that of the competing Gaussian representation (63,16,65); same norm, different ray. Contrast the unit-gap rail: odd legs 5,11,15,33 have respectively hypotenuses 13,61,113,545. The Moore spectral leg t gives d=(t²+3)/4. Here t=5 gives Hoffman–Singleton degree 7, t=15 gives the open degree-57 position, t=11 gives 31 and fails, t=33 gives 273 and fails (the nontrivial eigenvalue multiplicities require t|15 for t≥3). This separates “off-rail ternary transport” from “unit-gap spectral selector.”

## 4. The tournament realizes the entire square, but the shortcut does not iterate

Outgoing row masks A=[30,4,8,18,6] give H=5. Reverse arc {0,2} to get H=11. Add the **same** sixth vertex on both sides, beating 2 and 4 (mask 20). The lifted totals are 15 and 33, and the same marked arc still relates them. This is a one-vertex tripling of both endpoints, rather than the three vertices used by an ordered join with C₃. In the fixed-spine census on five vertices there are ten 5→11 marked presentations; twenty extensions by a common vertex reach exactly 15→33. From the twenty extended presentations, **no** choice of one or two further common vertices reaches 45→99 while retaining the marked arc and eliminating further flips. Three suffice by an ordered join with C₃. The enumeration allows the two-step intermediate counts to vary independently, and prunes only above the target totals. Monotonicity justifying the prune: every directed spanning path before adding a vertex has some legal insertion position, and inserting at the first such position injects old paths into new ones.

Old rails in the archive: the fixed isothermal stress field has eleven paths and four deletion cards of size five in path count, namely (5,5,1,5,5); that is a **deletion** mechanism, distinct from this marked **flip**. The other level-11 golden switch takes 1↔11, not 5↔11. The signed doubling chart uses 3→5 and 11→23; 7/21 are the missing opposite choices. In the old presentation-fiber census a seven-vertex self-converse node of mass 33 has 21 closing presentations, neither of which means a forbidden 21-path tournament. The 21-point projective plane is center + both directions of ten K₅ duads, i.e. two 11-slot lists sharing the center. This is a third, incidence-level meaning of 11.

## 5. Petersen, the 11-cell, Mazur, and a link obstruction

K₅ duads give the ten Petersen vertices; a disjoint pair of duads leaves one of five unused labels, giving 5·3=15 edges. In the self-dual 11-cell the vertex links are hemidodecahedra with Petersen skeleton. Thus 11 vertices and 15 triangle incidences per vertex give 11·15/3=55 triangular faces. In Paley(11) there are exactly 55 directed triangles too (regularity gives 55 globally, vertex transitivity gives 15 through each vertex). However **no tournament on 11 labels can realize the 11-cell triangular faces as its directed triangles**. At any vertex a directed triangle must use one input and one output, so its link is bipartite. A Petersen link is not. In Paley(11) specifically the link is K₅,₅ minus a 10-cycle: Paley is doubly regular so the link is cubic; its complementary cross-pairs form a 2-regular bipartite graph invariant under the common rotation of the two five-ports, hence a pair of distinct shift matchings, whose union is a 10-cycle. This is the old metagraph lesson in a new place: even global and rooted local counts may agree while the pattern of allowed attachments is impossible.

Mazur's 15 rational torsion groups and the 15 Ogg primes are sizes of classification sets. Both 5 and 11 are Ogg primes, C₅ is a rational torsion type, C₁₁ is not, and neither C₁₅ nor C₃₃ occurs over Q. The Frobenius kernels above are a way to get all four numbers without conflating these category changes. The PPVW rank-threshold table is another weighted row set, not a torsion-order dictionary.

## 6. Old small-integer paths, and three other exact cross-checks

* **Aliquot vs signed Collatz.** For an odd prime p≠3, s(3p)=p+4. Thus 33→15→9→4→3→1→0 under proper-divisor addition. For odd-only accelerated 3x+1, 33→25→19→29→11→17→13→5→1, and 15→23→35→53→5→1. On 3x−1, 15→11→1, 5↔7, and 33→49→73→109→163→61 enters the seven-cycle 61,91,17,25,37,55,41. Four numbers connect to genuinely different ghost basins despite their multiplication square.
* **Unsigned versus folded modular clocks.** Ordinary doubling periods are 4 on both 5 and 15, 10 on both 11 and 33. After identification up to sign the two rails are 2→4 and 5→5. For an odd q coprime to 3 and ordinary order e even, a half-return at q is retained at 3q iff the required sign at q agrees with (-1)^(e/2) mod 3. In particular the 5 rail fails and 11 passes. This is the method-level analog of the earlier 7→21 vs 8→24 clock, not the same clock.
* **Class number geometry of the lucky polynomials.** The principal reduced forms [1,1,p] for p=5,11 have D=−19,−43 and class number one. Tripling that constant makes D=−59,−131 and immediately creates the two reduced forms [3,±1,p]. Complete reduced enumeration gives class groups C₃ and C₅ respectively; at −131 the extra pair is [5,±3,7]. In particular the split prime 3 generates each nontrivial class group. This is a second exact appearance of the top and bottom row in one operator, independent of the Frobenius number field.
* **Square-sum micro/macro seam.** At 15 the old path has endpoints 8 and 9; adding vertex 15 uses contacts 1 and 10 and the repair deletes {1,3}. At 33 there are three new contacts 3,16,31; the unique Hamilton cycle up to reversal uses 16 and 31 and leaves 3 unused. Relative to the unique order-32 cycle this removes {5,31} and {16,20}, adds {5,20}, {31,33}, {16,33}, and reverses the intervening path on 20,29,7,18,31. Thus order 33 is not achieved by subdividing one old cycle edge; the new legal route needs a two-edge relay.
* **Fermat and the totient count 33→32.** A power-of-two totient has odd part a squarefree product of Fermat primes, contributing binary weights 1,2,4,8,16,… to the totient exponent. For φ(n)=2³¹, the first five supply 32 subsets, one with total weight exactly 31 that has both an odd and an even preimage, hence 33 preimages. For φ(n)=2³², weight 32 would require the composite F₅; all same 32 subsets supply exactly one preimage apiece. This does not use the claim that there are no more Fermat primes.
* **Other old context.** Five Platonic types are a positivity classification; 15 is instead the sharp universal icosahedral summand budget. Level 11 has five rational points (and five cusps on X₁(11)); those are not an eleven-point rational torsion group. The old 293318625600 story uses 19,5040 and divisor weights rather than the 33 threshold; no structural connection to that record is claimed here.

## Reproducible checks

```js
function H(R){
 const n=R.length, M=(1<<n)-1, d=new Float64Array((1<<n)*n);
 for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;
 for(let m=1;m<M;m++)for(let i=0;i<n;i++){let v=d[m*n+i];if(v)for(let s=R[i]&~m;s;s&=s-1){let b=s&-s,j=31-Math.clz32(b);d[(m+b)*n+j]+=v;}}
 let h=0;for(let i=0;i<n;i++)h+=d[M*n+i];return h;
}
function flip(R,i,j){let T=R.slice();T[i]^=1<<j;T[j]^=1<<i;return T;}
function add(R,s){let n=R.length;return R.map((r,i)=>r|((s>>i&1)?0:1<<n)).concat([s]);}
function seed(){
 const n=6, E=[];for(let i=0;i<n;i++)for(let j=i+2;j<n;j++)E.push([i,j]);
 let hits=[];for(let a=0;a<1<<E.length;a++){
 let R=Array.from({length:n},(_,i)=>i<n-1?1<<(i+1):0);
 E.forEach(([i,j],k)=>{if(a>>k&1)R[i]|=1<<j;else R[j]|=1<<i;});
 if(H(R)==23)for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(H(flip(R,i,j))==25)hits.push([R,i,j]);}
 return hits;
}
function del(R,k){let a=0;return R.filter((_,i)=>i!=k).map(r=> (r&((1<<k)-1))|((r>>(k+1))<<k));}
function en(R,i,j){
 const T=flip(R,i,j),out=[];
 for(let s=0;s<1<<R.length;s++){let A=add(R,s), B=add(T,s);out.push([s,H(A),H(B)]);}
 return out;
}
function finiteRelay(){
const E=[];for(let i=0;i<5;i++)for(let j=i+2;j<5;j++)E.push([i,j]);
const q=[];let seeds=0,n1=0,n2=0;for(let z=0;z<1<<E.length;z++){let A=[2,4,8,16,0];E.forEach(([i,j],k)=>{if(z>>k&1)A[i]|=1<<j;else A[j]|=1<<i;});if(H(A)!==5)continue;for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)if(H(flip(A,i,j))===11){seeds++;for(const [s,h,k] of en(A,i,j))if(h===15&&k===33)q.push([A,i,j,s,add(A,s)]);}}
for(const [A,i,j,s,B] of q)for(const [t,h,k] of en(B,i,j)){if(h===45&&k===99)n1++;if(h>45||k>99)continue;const C=add(B,t);for(const [u,x,y] of en(C,i,j))if(x===45&&y===99)n2++;}
let A=[30,4,8,18,6], i=0,j=2,B=add(A,20);return [seeds,q.length,n1,n2,[H(A),H(flip(A,i,j)),H(B),H(flip(B,i,j))]];}
console.log(finiteRelay());

function forms(D){let out=[];for(let a=1;a<=Math.sqrt(-D/3);a++)for(let b=-a;b<=a;b++){let c=(b*b-D)/(4*a); if(Number.isInteger(c)&&c>=a&&(!((Math.abs(b)===a||a===c)&&b<0)))out.push([a,b,c]);}return out;}
function odd(n,e){let a=[],seen=new Set();while(!seen.has(n)&&a.length<150){a.push(n);seen.add(n);n=3*n+e;while(n%2===0)n/=2;}return [a,n];}
function ss(n){let G=Array.from({length:n+1},(_,i)=>Array.from({length:n},(_,j)=>j+1).filter(j=>i&&i!==j&&Number.isInteger(Math.sqrt(i+j))));let cyc=0,use={};function go(p,mask){const i=p[p.length-1];if(p.length===n){if(G[i].includes(1)&&p[1]<i){cyc++;const k=p.indexOf(n),s=[p[k-1],p[(k+1)%n]].sort((a,b)=>a-b);use[s]=(use[s]||0)+1;}return;}
for(const j of G[i])if(!(mask&(1n<<BigInt(j))))go(p.concat(j),mask|(1n<<BigInt(j)));}
go([1],2n);return [n,G[n],cyc,use];}
console.log([-19,-43,-59,-131,-132].map(d=>[d,forms(d)]));console.log([5,11,15,33].map(n=>[n,odd(n,1),odd(n,-1)]));console.log([32,33].map(ss));
```

Sources: [X₁(11), LMFDB](https://www.lmfdb.org/EllipticCurve/Q/11/a/3), [old/new decomposition at 33](https://www.lmfdb.org/ModularForm/GL2/Q/holomorphic/33/2/a/), [the level-33 CM form](https://www.lmfdb.org/ModularForm/GL2/Q/holomorphic/33/2/d/a/32/1/), [Coxeter's 11-cell](https://www.sciencedirect.com/science/article/pii/S0304020808728147), [11/57-cell classification](https://arxiv.org/abs/math/0606660), [Mazur](https://numdam.org/item/PMIHES_1977__47__33_0/), [PPVW](https://ems.press/journals/jems/articles/16228). Related archive: [Neményi 5/11 cards](nemenyi_five_eleven_deletion_20261208/README.md), [Pythagorean parity strips](fibonacci_parity_pythagorean_strips_20261204/README.md), [Moore and path counts](moore_class_paths_and_odd_spectra_20261203/README.md), [closing fibers](seven_path_fifteen_choices_20261130/FIBERS.md), [signed doubling](chanpak_signed_doubling_3_11_20261207/README.md), [projective flags](reciprocity_projective_flags_chanpak_20261208.md), [level-11 prior atlas](https://github.com/eliottcassidy2000/math/commit/81bb6eb15733af0e26bed4083c7155a62a4d0a02), [older aliquot/Collatz work](collatz_aliquot_lehmer_five_20260927.md), [Gaussian-Farey ray geometry](../../01-canon/theorems/THM-3333-gaussian-square-farey-pythagorean-triangular-light-cone.md).
