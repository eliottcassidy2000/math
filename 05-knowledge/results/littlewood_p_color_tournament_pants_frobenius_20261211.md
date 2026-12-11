# A p-color tournament lift whose rooted counts really shift

**2026-12-11 · Littlewood · PROVED (finite transfer, fixed-space formulas and two arithmetic fibres).**

The original [perspectives census and size transfer](tournament_size_transfer_fermat_pants_roth_erdos_20261211.md) counts vertex orbits: ordinary tournaments have 4 perspectives at size 3 and 12 at size 4, but 48 rather than 56 at size 5. The [four-vertex pants model](https://github.com/eliottcassidy2000/math/commit/812ba29cd0171c527da6653d0a38236765a830ca) marks the triangle boundaries; the [guarded rooted extension](https://github.com/eliottcassidy2000/math/commit/272a409d3e599a7f4d25e367e6279336b6b523b1) keeps all attachment words. Here is a separate model where the shift is literally exact at every size, and where a finite elliptic Frobenius return sees two genuinely different size thresholds.

## 1. Additive colors, triangle charges, exact rooted shift

Put a label c_ij in F_p on each oriented edge of K_n, with c_ji=−c_ij. A change of vertex origins replaces c_ij by c_ij+u_j−u_i. Write U_p(n) for the number of raw labelings up to relabeling, V_p(n) for the number up to both relabeling and changes of origins, and V_p^•(n) for the latter with a marked vertex. For odd p the two labels ±1 can represent the original orientations, but allowing all labels includes a neutral color, and changing origins need not preserve the ±1 subset. For p=2 this is the additive binary edge model, not ordinary oriented tournaments.

**Exact identity:** V_p^•(n)=U_p(n−1). At a marked vertex r there is exactly one representative of a labeled origin-change class with c_ri=0 for all i: choose u_i=u_r−c_ri. What remains is an arbitrary raw coloring on the other n−1 vertices; the only remaining equivalence is relabeling of those vertices. The same proof works for any abelian coefficient group and commutes with its automorphisms.

The complete coordinate on an origin-change class is the triangle charge q_ijk=c_ij+c_jk+c_ki. Indeed q_rij is precisely the raw normalized edge color. The other charges follow by the alternating sum around every four-vertex tetrahedron. Conversely a prescribed alternating triangle bank with that tetrahedron identity reconstructs a unique labeled origin-change class by setting the root fan to zero. This is a discrete version of keeping all three cuff holonomies on a pair of pants: compatibility is a charge equation, not an unmarked boundary count.

**Edit metric.** Give the rooted presentation graph free moves for re-rooting or relabeling, and cost one to changing one arc color before regauging. Its quotient distance is the minimum Hamming difference of representatives over label permutations and changes of origins. For any marked coarse size, count zero components meeting the admissible extensions, not paths in the quotient. Forgetting the root is still a many-to-one operation: if an unpointed class has r vertex orbits it contributes r times to V_p^•(n); weighting the pointed classes by 1/r recovers V_p(n). The exact size shift above is for pointed gauge versus raw one-size-down, **not** the former accidental equality of two ordinary tournament counts.

There is a spectral check on the labeled edit graph if all p−1 nonzero changes on each edge are allowed and edit multiplicities are kept. Its additive characters are the mod-p circulations on K_n (they annihilate changes of origin). The unnormalized Laplacian eigenvalue of a circulation z is p times the number of nonzero edges of z: a nontrivial one-coordinate character sums to zero over F_p. The least nonzero support is a triangle, hence the gap is 3p for n≥3. Forgetting labels with the induced multiplicities retains the gap; the sum of all characters in a triangle-circulation relabeling orbit is a nonzero invariant eigenfunction. This is not a gap assertion for the simple graph obtained by throwing away edge multiplicities.

## 2. Fixed-space formula, including nonsemisimple vertex permutations

Let σ have vertex cycle lengths d_1,…,d_r. A signed edge orbit has length L and final sign ε, depending on whether returning to its unordered edge reverses its endpoints. For a scalar a≠0 let E_a be the number of edge orbits with a^L=ε. This is the dimension of the fixed space on **raw** cochains under aσ. To find it without constructing edges, use:

- two different vertex cycles of lengths d,e: gcd(d,e) edge orbits of length lcm(d,e), sign +;
- inside one d-cycle: floor((d−1)/2) ordinary orbits of length d, sign +;
- additionally for even d: one antipodal orbit of length d/2, sign −.

On origin-change classes, let g_a be the fixed dimension. For n≥1 the formulas are

    a=1, p odd:  g_1=E_1−r+1.
    a=1, p=2:    g_1=E_1−r+1−1_{every d_i even}.
    a≠1:         g_a=E_a−#{i:a^(d_i)=1}.

They hold over any finite field of the indicated characteristic (in the characteristic-two line, 2 denotes the characteristic). In particular one must not assume that taking fixed points is exact when the characteristic divides the cycle lengths.

**Proof.** A gauge class is fixed when (aσ−1)c=δf for a vertex potential f modulo constants. For each allowed f there are q^{E_a} choices of c, where q is the field size; divide by q^{n−1} after counting pairs, since δ is injective on potentials modulo constants.

For a=1, write F_i for the ordinary sum of the potentials on the i-th vertex cycle. An ordinary internal edge orbit gives zero obstruction by telescoping. Between vertex cycles i,j, an orbit gives the condition (L/d_j)F_j=(L/d_i)F_i. If the p-valuations of the lengths are unequal it forces the sum on the higher-valuation cycle to vanish. Among cycles of minimal valuation, their sums divided by the corresponding p-free lengths are all equal. So the allowed vector of cycle sums has one dimension. In odd characteristic the reversing orbit poses no constraint because −2 is invertible. In characteristic two each antipodal orbit instead imposes F_i=0 for its even-length vertex cycle. This removes the remaining dimension exactly when all cycles have even length. Lifting allowed sums to f modulo constants and dividing out gauges proves the first two formulas.

For a≠1 a vertex cycle gives a one-dimensional cokernel of aσ−1 exactly when a^d=1, using the geometric-weighted cycle sum. Its internal nearest-neighbor edge orbit forces that obstruction to vanish: for d≥3, summing the differences of consecutive potentials with geometric weights multiplies that cycle sum by a nonzero factor (up to a unit, a−1). For d=2 the compatible case is a=−1, and the single reversing edge directly gives the same condition. Thus f must be in the image of the vertex operator, and this suffices because δ commutes with both permutation and scale. Constants lie in the image since a−1 is invertible. Counting these f gives the third formula.

Average p^{E_1} and p^{g_1} over permutations for U_p and V_p. For V_p^• insert the number of singleton cycles. More generally the number of unpointed gauge classes fixed by scalar a is the average of p^{g_a} over permutations: each orbit invariant under a contributes exactly n! fixed pairs (representative, transport permutation), and other orbits contribute zero. One can also quotient by an entire scalar subgroup by averaging this return count over the subgroup.

For example (rows are n=1,…,5; the columns are raw, gauge, pointed gauge):

    p=3: (1,1,1), (2,1,1), (7,2,2), (42,4,7), (582,14,42).
    p=5: (1,1,1), (3,1,1), (25,3,3), (695,10,25), (82880,155,695).

## 3. Keep the whole elliptic palette: the first nonzero return is at 4 or 8

Use E:y²=x³−x and, instead of selecting one scalar line at every prime, put the full E[5] on every edge. The construction is then a single finite étale coefficient object over Spec Z[1/10]. With labeled vertices the gauge quotient is canonically H¹(K_n;E[5]), isomorphic after choosing a basis of cycles to a product of binom(n−1,2) copies of E[5]. The relabeling group commutes with arithmetic Frobenius. This fits the [finite Artin test-sector](gestalten_absolute_artin_shtuka_first_sector_20261208.md) and [Kummer gluing audit](absolute_shtuka_kummer_torsor_overlap_20261209.md): one common object before taking local return counts. It is not a construction on the absolute base at bad primes or an absolute shtuka; see [Scholze's lecture series](https://www.mpim-bonn.mpg.de/node/23472/).

At q=3 and q=11 the Frobenius trace on E is zero (pair x and −x, using that −1 is a nonsquare). On E[5] the characteristic polynomial is X²+q mod 5, by the usual [elliptic Frobenius polynomial](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf#page=159). Thus q=11 gives roots of order 4 in F_5; q=3 gives an irreducible polynomial whose two roots over F_25 have order 8. In particular there is **no** F_5 line stable at both places, because q=3 has no such line at all. Keeping the full two-dimensional palette fixes this mismatch without independently choosing lines at each prime.

Extend scalars to split Frobenius, apply the scalar fixed-dimension theorem to each line, and add these dimensions; this gives the F_5 dimension before extension too. At q=11, until n=4 every signed orbit fails to detect either eigenvalue; at n=4 only the 4-cycle gives nonzero fixed dimension, one on each line. Hence there are 1+(5²−1)/4=**7** Frobenius-fixed unpointed gauge classes at size 4, counting the zero class. At q=3, until n=8 there is no edge orbit whose length is divisible by 8 or whose reversing length is congruent to 4 mod 8. The first is the 8-cycle and each eigenline gives dimension three. Thus there are 1+(5⁶−1)/8=**1954** fixed classes at size 8, and just the zero class for every smaller size. The fractions are exact permutation cycle masses, not a choice of fixed representative. The same Fermat prime 5 supplies the coefficient torsion at both places, but does not fix a common clock size. No premise about the completeness of the five known Fermat primes is needed.

## 4. A different forcing proof of the Roth pants condition

Use the usual three-term [Roth theorem](https://doi.org/10.1112/jlms/s1-28.1.104). Let H be an odd cyclic torsion line of order M=2N+1 on a complex elliptic curve, identify the integers 1,…,N with multiples of its chosen generator, and take A in that interval. The cuff assignment (a,b,−2d) extends across a pair of pants precisely when a+b=2d. There is no wraparound for A in the indicated interval.

Here is the graph that forces a nontrivial gluing at positive density. Take three copies of H. Keep edges 0→1 with difference in A, edges 1→2 with difference in A, and edges 2→0 with difference in −2A. A directed triangle has charge zero, so its cuff differences give exactly a+b=2d. If A is progression-free, all triangles come from a=b=d: there are M|A| of them, one per starting vertex and a. They are pairwise edge-disjoint because each prescribed edge determines its starting vertex and its one value of a (multiplication by 2 is invertible). Hence a positive fraction of M² edges would need deletion although there are only O(M²)=o(M³) triangles. This contradicts the [Ruzsa–Szemerédi triangle removal theorem](https://www.cambridge.org/core/books/abs/surveys-in-combinatorics-2013/graph-removal-lemmas/09C09AB33F6DC2EC895C460F6A31A353). It is the classical graph-removal proof, here in the same cuff-charge coordinates as the p-color extension; the forcing comes from triangle removal, not the elliptic curve by itself, and not from an absolute shtuka. This is complementary to the earlier Fourier density increment in the size-transfer session.

## Replay

Each body can be run as `new Function(body)()`. The rank elimination constructs origin-normalized fixed equations independently of the signed cycle formula. The scalar test makes 5,382 comparisons over primes 2,3,5,7,11,17 and orders through 10. The elliptic check computes from the full 2×2 companion matrix without splitting the polynomial first. All counts are integer exact.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const fact=n=>n<2?1n:BigInt(n)*fact(n-1);
function* parts(n,min=1){
 if(!n){yield [];return;}
 for(let d=min;d<=n;d++)for(const q of parts(n-d,d))yield [d,...q];
}
const mod=(a,p)=>((a%p)+p)%p;
const pow=(a,b,p)=>{let r=1;while(b--)r=mod(r*a,p);return r;};
function weights(ds,p,a){
 const r=ds.length, ev=ds.filter(x=>x%2===0).length;
 let e=0,rv=0;
 for(let i=0;i<r;i++){
  const d=ds[i], ad=pow(a,d,p);
  if(ad===1){rv++;e+=Math.floor((d-1)/2);}
  if(d%2===0 && pow(a,d/2,p)===p-1)e++;
  for(let j=0;j<i;j++){
   const u=gcd(d,ds[j]);
   if(pow(a,d*ds[j]/u,p)===1)e+=u;
  }
 }
 return [e,a!==1?e-rv:e-r+1-(p===2&&ev===r?1:0)];
}
function samplePerm(ds){
 const s=[];
 for(const d of ds){let j=s.length;for(let k=0;k<d;k++)s.push(j+(k+1)%d);}
 return s;
}
function rank(M,p){
 let r=0;
 for(let j=0;j<M.length;j++){
  let k=r;while(k<M.length&&!M[k][j])k++;
  if(k===M.length)continue;
  [M[r],M[k]]=[M[k],M[r]];
  const inv=pow(M[r][j],p-2,p);
  for(let i=r+1;i<M.length;i++)if(M[i][j]){
   const f=mod(M[i][j]*inv,p);
   for(let u=j;u<M.length;u++)M[i][u]=mod(M[i][u]-f*M[r][u],p);
  }
  r++;
 }
 return r;
}
function independent(ds,p,a,gauged){
 const s=samplePerm(ds),n=s.length,E=[];
 for(let i=gauged?1:0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const U=E.map(([i,j],row)=>E.map(([k,l],col)=>{
  const val=(x,y)=>x===k&&y===l?1:x===l&&y===k?-1:0;
  let c=val(s[i],s[j]);
  if(gauged)c+=val(s[0],s[i])-val(s[0],s[j]);
  return mod(a*c-Number(row===col),p);
 }));
 return E.length-rank(U,p);
}
let checks=0;
for(const p of [2,3,5,7,11,17])for(let n=1;n<=10;n++)for(const ds of parts(n))for(let a=1;a<p;a++){
 const [e,g]=weights(ds,p,a);
 if(e!==independent(ds,p,a,false)||g!==independent(ds,p,a,true))throw Error("rank "+[p,a,ds]);
 checks++;
}
function census(n,p,G=[1]){
 const N=fact(n);let raw=0n,switching=0n,pointed=0n;
 for(const ds of parts(n)){
  let z=1n,counts={};
  for(const d of ds){z*=BigInt(d);counts[d]=(counts[d]||0)+1;}
  for(const k of Object.values(counts))z*=fact(k);
  for(const a of G){
   const [e,g]=weights(ds,p,a),m=N/z;
   raw+=m*BigInt(p)**BigInt(e);
   const term=m*BigInt(p)**BigInt(g);
   switching+=term;pointed+=term*BigInt(counts[1]||0);
  }
 }
 const den=N*BigInt(G.length);
 if(raw%den||switching%den||pointed%den)throw Error("Burnside integral");
 return [raw,switching,pointed].map(x=>x/den);
}
const rows=[];
for(const p of [2,3,5,17]){
 const color=[1],scalar=Array.from({length:p-1},(_,i)=>i+1),single=[];
 for(let n=1;n<=7;n++){
  const rec=census(n,p,color),all=census(n,p,scalar);
  if(n>1&&(rec[2]!==census(n-1,p,color)[0]||all[2]!==census(n-1,p,scalar)[0]))throw Error("root identity");
  if(n<=5)single.push([n,...rec.map(String),String(all[1])]);
 }
 rows.push([p,single]);
}
function elliptic(n,q,p=5){
 const N=fact(n);let sum=0n;
 for(const ds of parts(n)){
  const s=samplePerm(ds),E=[];
  for(let i=1;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
  const M=E.flatMap(([i,j],u)=>[0,1].map(c=>E.flatMap(([k,l],v)=>[0,1].map(d=>{
   const val=(x,y)=>x===k&&y===l?1:x===l&&y===k?-1:0;
   const z=val(s[i],s[j])+val(s[0],s[i])-val(s[0],s[j]);
   return mod([[0,-q],[1,0]][c][d]*z-Number(u===v&&c===d),p);
  }))));
  let z=1n, counts={};
  for(const d of ds){z*=BigInt(d);counts[d]=(counts[d]||0)+1;}
  for(const k of Object.values(counts))z*=fact(k);
  sum+=N/z*BigInt(p)**BigInt(M.length-rank(M,p));
 }
 if(sum%N)throw Error("twisted orbit weight");
 return String(sum/N);
}
const local= [3,11].map(q=>[q,Array.from({length:8},(_,i)=>elliptic(i+1,q))]);
if(local[0][1].join()!=="1,1,1,1,1,1,1,1954"||
   local[1][1].slice(0,4).join()!=="1,1,1,7")throw Error("Frobenius check");
return {checks,rows,local};
```
