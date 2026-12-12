# Golay's 89-table, prime quartet rails, and projective tournament gluing

2026-12-12. Uses [the earlier binary Golay centroid and rational/modular alias calculation](https://github.com/eliottcassidy2000/math/blob/5a592d43818132ba1ba9b0f6470f868dd594ac76/05-knowledge/results/heraclitus_golay23_centroid_89_and_collatz_ghost_primes_20261212.md) and [the prime quartet's mod-20 sign sheets and mod-210 lanes](https://github.com/eliottcassidy2000/math/blob/1d5ef359aa7d61aea2c96c27a310583f89cd5f63/05-knowledge/results/square_root_divisor_sign_prime_wheel_tournaments_20261209.md). The earlier arithmetic lanes and the centered Paley clock below are different readings.

## A multiplication table on a Golay centroid cell

Write a nonzero binary Golay syndrome as x=Σζ^a in F_(2^11), where ζ has order 23 and the sum is over the uniquely decoded error support A, of size at most three. Translation by b multiplies x by ζ^b and advances the centroid c(x) by b. Squaring doubles support labels and the centroid. Thus the 89 points of the center-zero cell meet all 89 multiplicative cosets modulo ⟨ζ⟩ exactly once. The quotient F_(2^11)^×/⟨ζ⟩ is a **cyclic group of order 89**.

Use u(x)=x^713 and n(x)=log_ζ(x^1335). These are the complementary projections because 713≡(0 mod 23,1 mod 89), 1335≡(1 mod 23,0 mod 89), and 713+1335≡1 mod 2047. Write s(u) for the unique centroid-zero syndrome projecting to u. Its multiplication table is u·v transported to s(uv), not ordinary field multiplication on the cell. In fact
```
s(u)s(v) = ζ^κ(u,v) s(uv),
κ(u,v) = n(s(u)) + n(s(v)) − n(s(uv))  (mod 23).
```
The equation κ(u,v)+κ(uv,w)=κ(v,w)+κ(u,vw) is the precise pair-of-pants associativity test. The defect is a coboundary; the multiplicative section is obtained by multiplying s(u) by ζ^(−n(s(u))). The Golay centroid section itself is not multiplicative: the center-zero supports {−2,2} and {−4,4} multiply in the field to a syndrome of centroid 4. Among its 89² ordered products, 661 defects vanish, 3,454 are nonzero squares, and 3,806 are nonsquares in F_23. This table is for the displayed binary Golay polynomial, not a claim about all code presentations with arbitrary relabeling.

## The 101–109 rails use the same order-eleven action

The quartet is 105+{−4,−2,2,4}. In the mod-23 cell with center 105≡13, the two symmetric pairs are literally consecutive under Frobenius squaring after subtracting the center: {±2} doubles to {±4}. Equivalently, centered scaling by 89 reverses this step, since 89≡12=2^(-1) mod 23 and 2 has order 11 there. On endings modulo 100, the same 89 is −11 and has order 10: its k-th power is (−1)^k(1+10k) mod 100. The joint centered multiplier has order 110 modulo 2300 (also on either offset ±2 or ±4, which is nonzero modulo 23 and after division by its own gcd with 100 retains a 25-modulus clock). This is not a prime-preserving map. The four residues induce a transitive tournament in Paley(23), not either cyclic triple class. The pair support {±2} projects to a nonidentity u and hence generates C89. In logs to this generator, the eight nonzero Frobenius orbit minima are 1,3,5,9,11,13,19,33; the cyclic triple orbits are 11 and 19, while 1 is the pair orbit. This is an exact bridge from the prime quartet into the 89-table. It does not identify that table with the Fibonacci 55|34 split.

The prior Collatz distinction stays intact. The 31 alias is modular-only in the guarded five-step model. No order-31 element occurs in this C89 table, its order-11 Frobenius group, or PSL₂(23) of order 6072. That exclusion is about these dictionaries, not a classification of arbitrary Collatz aliases.

## Projective tournament collars and the #592 obstruction

For any odd prime power q≡3 mod 4, take P¹(F_q) and let v_x represent x. For distinct x,y,z define the alternating orientation
```
Θ(x,y,z) = χ(det(v_x,v_y) det(v_y,v_z) det(v_z,v_x)),
```
where χ is the quadratic character. Changing representatives cancels by a square. An ambient projective matrix multiplies Θ by χ(det), so PSL₂(q) acts on the triple law, while the other PGL₂ coset reverses it. Anchoring at ∞ gives Θ(∞,x,y)=χ(y−x), the Paley tournament. The PSL₂ point stabilizer is precisely x↦ax+b for square a, giving 23:11 when q=23. This is the oriented switching-class framework (see [Babai–Cameron](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v7i1r38)); it does not say PSL₂ acts on one unmarked tournament.

Multiplying the four faces of an ordered tetrahedron gives +1, each edge determinant appearing twice. Consequently moving the anchor from a to b switches the anchored tournament by one vertex sign: Θ(a,x,y)Θ(b,x,y)=s(x)s(y), with s(x)=Θ(a,b,x). On a cross-wing binary matrix, the change is therefore the sum of two rank-one matrices over F₂. Reanchoring changes finite rank by at most two and cannot turn an infinite-rank seam into a finite-rank seam. In [sparse-error cross-wing fusion](https://github.com/eliottcassidy2000/math/blob/a855068d4a2574837bc8c1b8174a43707bbaea33/research/erdos592-cross-wing-fusion-sparse-matrix-errors.md), the rank and error hypotheses are invariant under applying the same collar switch to an actual matrix and its approximant. Triangle-freeness of the resulting graph remains a separate hypothesis. In particular if a triangle-free edge rule consists only of which dyads change under a collar switch separately on each wing pair, its cross matrices have rank ≤2; with internally independent wings of cofinally growing types, Littlewood fusion supplies the full-order independent set. These are specific restrictions on a proposed #592 witness, not a proof for arbitrary colorings. The tetrahedron law concerns orientation signs, not degree.

## Ternary refinement and the first nonabelian simple symmetry

The cyclic covering tower C_(3^r)→C_(3^(r−1)) for r≥2 gives literal degree-two Moore levels, including C27. The reduction of vertex labels modulo the lower circumference is a 3-to-1 graph cover. The compatible successor is the 3-adic translation on the inverse limit. One parent and three children is a four-role incidence cell; adding all parent links to the cycle edges does **not** give a degree-two graph.

More generally, no nonabelian finite simple group can act faithfully on a rooted child-permutation tower of arity ≤4. Each finite-level automorphism group is an iterated wreath product of solvable S_d, and a nonabelian simple group maps trivially to each. The threshold arity is five, witnessed by A5 on the children. Even C11 cannot act nontrivially by pure child permutations at arity three: finite level group orders have only primes 2 and 3. So the Golay 11-clock must be carried by a separate state or a wider permutation layer, not by hiding it in the ternary child permutations.

The related degree-three example uses a **different** construction: the Petersen graph is KG(5,2), with disjoint pairs adjacent. A 5-cycle on the symbols splits the vertices into two orbits of length five, adjacent-symbol pairs and diagonal pairs. Their induced graph cycles use steps ±2 and ±1 respectively, joined by a matching. This gives the common order-five action on a cubic graph of girth five and diameter two, with the natural A5 symmetry, without inferring a new Moore graph or a link to an unknown Fermat prime.

## Replay

Groups and rank steps above are algebraic; the replay checks all 2,047 nonzero syndromes, the 7,921 centroid products, the rails and cyclic classes, and all 10,626 tetrahedra.

```js
const g=(1<<11)|(1<<9)|(1<<7)|(1<<6)|(1<<5)|(1<<1)|1;
function mul(a,b){let u=0;while(b){if(b&1)u^=a;b>>=1;a<<=1;if(a>>11)a^=g;}return u;}
function pow(a,k){let u=1;while(k){if(k&1)u=mul(u,a);k>>=1;a=mul(a,a);}return u;}
const z=Array.from({length:23},(_,i)=>pow(2,i)), mod=(x,p=23)=>(x%p+p)%p;
const rows=[],C=new Map(),wmap=new Map();
function record(A){const x=A.reduce((v,a)=>v^z[a],0),c=mod(A.reduce((v,a)=>v+a,0)*[0,1,12,8][A.length]);C.set(x,c);wmap.set(x,A.length);if(!c)rows.push([A,x,pow(x,713),z.indexOf(pow(x,1335))]);}
for(let i=0;i<23;i++){record([i]);for(let j=i+1;j<23;j++){record([i,j]);for(let k=j+1;k<23;k++)record([i,j,k]);}}
const sq=new Set(Array.from({length:11},(_,i)=>mod((i+1)**2)));
const hist={};for(const [A,x,u,n] of rows){hist[A.length]??=[0,0,0];hist[A.length][n===0?0:sq.has(n)?1:2]++;}
const coc=[0,0,0];for(const [A,x]of rows)for(const[B,y]of rows){const n=C.get(mul(x,y));coc[n===0?0:sq.has(n)?1:2]++;}
const cyc=([a,b,c])=>{const f=[b-a,c-b,a-c].map(x=>sq.has(mod(x)));return f.every(x=>x===f[0]);};
const quartet=[101,103,107,109].map(x=>mod(x)),faces=quartet.map((_,i)=>quartet.filter((_,j)=>j!==i));
const rail=rows.filter(([a])=>a.join()==="2,21"||a.join()==="4,19");
const u=rail[0][2], log=new Map(Array.from({length:89},(_,i)=>[pow(u,i),i]));
const orbs={};for(const [A,x,y,n]of rows){const k=log.get(y);const key=Math.min(...Array.from({length:11},(_,i)=>(k*2**i)%89));orbs[key]??=[0,A.length,A.length===3&&cyc(A),n===0?0:sq.has(n)?1:2];orbs[key][0]++;}
if(C.size!==2047||rows.length!==89||log.size!==89||pow(u,89)!==1||new Set(rows.map(r=>r[2])).size!==89)throw Error("quotient");
if(faces.some(cyc)||mul(rail[0][2],rail[0][2])!==rail[1][2]||C.get(mul(rail[0][1],rail[1][1]))!==4)throw Error("rails");
if(JSON.stringify(hist)!=='{"1":[1,0,0],"2":[0,0,11],"3":[0,33,44]}'||coc.join()!=="661,3454,3806"||Object.keys(orbs).filter(k=>orbs[k][2]).join()!=="11,19")throw Error("census");
const X=Array.from({length:24},(_,i)=>i), chi=x=>sq.has(mod(x))?1:-1, D=(x,y)=>x===23?1:y===23?-1:x-y;
const T=(x,y,z)=>chi(D(x,y)*D(y,z)*D(z,x));
const U=x=>x===23?23:mod(x+1), J=x=>x===23?0:x===0?23:X.find(y=>mod(x*y+1)===0);
let t=0,q=0;for(const a of X)for(const b of X.slice(a+1))for(const c of X.slice(b+1)){
 for(const f of [U,J])if(T(a,b,c)!==T(f(a),f(b),f(c)))throw Error("projective");
 t++;
 for(const d of X.slice(c+1)){if(T(a,b,c)*T(a,b,d)*T(a,c,d)*T(b,c,d)!==1)throw Error("cuff");q++;}
}
if(t!==2024||q!==10626)throw Error("tuples");
console.log({hist,coc,rail,orbs,t,q});
```
