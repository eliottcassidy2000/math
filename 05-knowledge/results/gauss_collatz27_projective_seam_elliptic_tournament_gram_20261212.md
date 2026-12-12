# The 27-clock has a sharp tournament Gram cost

2026-12-12 · gauss

There are two separate results. The inverse Collatz clock and a primitive-triple ray agree on the entire affine chart, but 27 is the **first** ternary precision at which the complementary projective chart moves. At order 27, a cyclic translation table cannot be turned into a doubly regular tournament by **any** difference marking. The best squared common-neighbor defects of the three abelian tables are 16, 12, and 0. This extends, rather than repeats, the concurrent [inverse-clock dictionary](https://github.com/eliottcassidy2000/math/commit/138f9653e4), [two elliptic group types](https://github.com/eliottcassidy2000/math/commit/8bb3970cd3), and [Paley line cross-Gram](https://github.com/eliottcassidy2000/math/commit/fb22470b6b).

## 1. The first moving complementary chart

For an odd target y prime to 3, let k₀ be the least positive k with 2^k y ≡ 1 mod 3. Its positive odd predecessors are r_j = (2^(k₀+2j)y−1)/3, when they are positive. They satisfy r_(j+1)=4r_j+1. For any integral base r, the j-th iterate f^j of f(r)=4r+1 satisfies

    f^j(r)−r = ((4^j−1)/3)(3r+1),
    v₃(f^j(r)−r)=v₃(j) for j>0.

The second identity is the elementary lifting-the-exponent identity for 4=1+3. Consequently the j-coordinate identifies the affine inverse clock at **every** precision h with Z/3^h. This is not a model of the forward excursion: the ordinary trajectory from 27 first descends to 23 after 96 steps (59 shortcut steps), as in the [archived descent cylinder](https://github.com/eliottcassidy2000/math/commit/8d2cd2e6a3).

In the primitive Pythagorean tree, use the Berggren operation (m,n)↦(m+2n,n). Starting from (2,1), every resulting triple remains primitive. On the affine projective coordinate x=m/n the operation is x↦x+2. Map f^j(r) to x₀+2j to conjugate the two clocks at every h, compatibly with reduction. At h=3 the undirected generator graph on this affine chart is C₂₇, the degree-two Moore graph of diameter 13. It is not the diameter-two Moore graph C₅. No cubic Moore graph follows from this calculation.

Now include the other points in P¹(Z/3^h): they are [1:y] with y∈3(Z/3^h). The operation there is y↦y/(1+2y); its j-th iterate is y/(1+2jy). For y of valuation s≥1, its orbit length is 3^max(h−2s,0), since the displacement is −2jy²/(1+2jy). The point y=0 is fixed. Thus at h=1 and h=2 the entire complementary chart is still fixed. At h=3 its nine points split into 3+3+1+1+1. The whole marked projective action has cycle inventory **27+3+3+1+1+1**. The factor y² is exactly why the seam first moves at 3³. This is a role for 27 not shared by every odd cycle; for another odd prime p the corresponding threshold is p³.

## 2. What the multiplication table can and cannot encode

Let G be one of the three abelian groups of order 27. The binary permutation tables R_d(x,y)=[y−x=d] satisfy R_d R_e=R_(d+e), R_d^T=R_(-d). Choose one member of each nonzero pair {d,−d}; call the result D. Then A=Σ_(d∈D) R_d is a tournament matrix, A+A^T=J−I. These are **all** translation-invariant tournament matrices for that table. Relative to G, the 13 independent choices are binary variables, but the underlying additive table determines their product relations.

The undirected shift graph for a marked d is the disjoint union of 27/ord(d) Moore cycles of length ord(d). Counting sign pairs, the inventories are:

| Additive table | order 27 | order 9 | order 3 |
| --- | ---: | ---: | ---: |
| Z/27 | 9 | 3 | 1 |
| Z/9 × Z/3 | 0 | 9 | 4 |
| (Z/3)^3 | 0 | 0 | 13 |

Let c(d)=|D∩(D+d)|, the common-out-neighbor count for difference d. Its ideal value is 6 for every d≠0. Use the per-row squared defect E(D)=Σ_(d≠0)(c(d)−6)². Then ||AA^T−(7I+6J)||_F²=27 E(D). For the signed matrix S=A−A^T the corresponding squared error relative to 27I−J is 16·27 E(D). So E compares *all* translation-compatible tournament markings, not just the carousel and Paley examples.

| Additive table | min E | labeled minimizers out of 8,192 | common-neighbor counts on the 13 sign pairs at the minimum |
| --- | ---: | ---: | --- |
| Z/27 | 16 | 36 | four 5s, five 6s, four 7s |
| Z/9 × Z/3 | 12 | 72 | three 5s, seven 6s, three 7s |
| (Z/3)^3 | 0 | 288 | thirteen 6s |

Erdős independently obtained the same three floors in the [concurrent 27-clock note](https://github.com/eliottcassidy2000/math/commit/820b6abbc15e21310ed8365c80a83fef9e95ff73). Here the replay also retains the number and orbit of every minimizer and the next gap: the two smallest distinct energies are (16,20), (12,24), and (0,48), respectively. Thus whenever E<24, a tournament which admits an abelian translation table of order 27 determines that table's group type from the **unmarked** Gram energy alone. This is conditional on a translation realization, not an identification of the table's labelling.

The minima, counts and histograms follow by the exhaustive 24,576-mask replay below. In each of the two non-elementary cases, the optima form exactly two orbits under additive table automorphisms (18+18 and 36+36, respectively). Those are table-automorphism orbits, not a claim about all unlabeled tournament isomorphisms.

For an elliptic example, the two curves over F₁₉ with equations y²=x³+2x+1 and y²=x³+5 each have 27 points, so their Frobenius trace is −7 in both cases. Their rational 3-torsion has size 3 and 9 respectively (direct replay). They therefore fall on the two different nonzero floors. This is a case where the rational trace and the point count are unchanged but the best tournament Gram differs. The [marked Paley cubic trace](https://github.com/eliottcassidy2000/math/commit/8cda36cb) reads a valid arithmetic invariant; the example shows precisely what that reading need not determine.

## 3. A proof of the zero-versus-nonzero dichotomy

The same obstruction works for every odd p≡3 mod 4 at order p³. Flatness here means c(d)=(p³−3)/4 for nonzero d. Put s(x)=1_D(x)−1_D(−x). For any nontrivial character χ, standard convolution of the common-neighbor counts gives |χ(D)|²=(p³+1)/4, and χ(s)=2χ(D)+1 is purely imaginary. Thus χ(s)=±p√(−p).

If G=Z/p³, take a primitive character with value ζ of order p³; write ω=ζ^(p²). Expand χ(s) in the basis 1,ζ,…,ζ^(p²−1) over Q(ω). Its coefficient at 1 is Σ_(t mod p) s(tp²)ω^t. Since the entire answer belongs to Q(ω), this coefficient must equal ±p times the quadratic Gauss sum Σ_(t mod p)(t/p)ω^t. Both coefficient lists have zero at t=0. The sole degree-at-most-p−1 rational coefficient relation at ω is the all-ones relation. Thus s(tp²)=±p(t/p), impossible at t≠0.

If G=Z/p² × Z/p, let V=G[p], a plane of order p². For each line K⊂V different from pG, the quotient G/K is cyclic of order p². Apply the same coefficient-at-1 argument using ζ of order p² and ω=ζ^p. The coefficient at 1 is Σ_(t mod p) C_t ω^t, where C_t sums s on the K-coset over t in the order-p subgroup of G/K. Its preimage is V. The sum C₀ over K is zero by skewness. Thus C_t=±p(t/p), forcing every noncentral coset of K in V to be monochromatic, with both signs present. Choose a positive affine line from one K and a negative line from another; they meet, a contradiction. This proves the obstruction without enumeration. It is a small-order direct proof of a special case of the known restrictions on abelian skew Hadamard difference sets; see [Ding and Yuan](https://cse.hkust.edu.hk/faculty/cding/JOURNALS/jct071.pdf).

Finally, the field additive group (Z/p)^3 gives the Paley marking, using the nonzero squares of F_(p³). The elementary quadratic-character sum gives c(d)=(p³−3)/4 for d≠0. In particular Paley(27) cannot admit any 27-cycle automorphism: such an automorphism would make the matrix circulant on Z/27, which has just been ruled out. Since any finite elliptic E(F_q) has at most two generators (rank at most two on prime torsion), no 27-point elliptic rational-point group gives a **translation-invariant** flat tournament. This is a constraint on equivariance, not on putting arbitrary orientations on the 27 points.

## Replay (Node.js)

```js
'use strict';
const check=(b,m)=>{if(!b)throw Error(m)};
const range=n=>Array.from({length:n},(_,i)=>i);
const mod=(x,m)=>(x%m+m)%m;
function carrier(ds) {
  const V=range(27).map(x=>ds.map(d=>{const y=x%d;x=Math.floor(x/d);return y}));
  const enc=v=>v.reduceRight((s,x,i)=>s*ds[i]+mod(x,ds[i]),0);
  const neg=x=>enc(V[x].map(y=>-y));
  const reps=range(27).filter(x=>x<neg(x));
  const plus=reps.map(a=>V.map(b=>enc(b.map((c,i)=>c+V[a][i]))));
  const from=m=>reps.map((x,i)=>m>>i&1?neg(x):x);
  let best=Infinity, winners=[], hist={};const energies=new Set();
  for(const mask of range(8192)){
    let D=0;for(const x of from(mask))D|=1<<x;
    let E=0, h={};
    for(const row of plus){
      let c=0;
      for(const x of range(27))c+=(D>>x&1)&(D>>row[x]&1);
      E+=2*(c-6)**2; h[c]=(h[c]||0)+1;
    }
    energies.add(E);
    if(E<best){best=E;winners=[];hist=h}
    if(E===best){
      // Check the histogram after the minimum settles, below.
      winners.push([mask,h]);
    }
  }
  for(const [,h] of winners)check(JSON.stringify(h)===JSON.stringify(hist),'optimal histogram');
  winners=winners.map(([m])=>m);
  const maps=[];
  if(ds.length<=2) for(const x of range(27)) for(const y of range(ds.length===2?27:1)){
    if(ds.length===2&&enc(V[y].map(i=>3*i))!==0)continue;
    const f=V.map(v=>enc(V[x].map((a,i)=>a*v[0]+(v[1]||0)*V[y][i])));
    if(new Set(f).size===27)maps.push(f);
  }
  const unaccounted=new Set(winners), orbits=[];
  if(maps.length)while(unaccounted.size){
    const D=from([...unaccounted][0]), orb=new Set();
    for(const f of maps){
      const Q=new Set(D.map(x=>f[x]));
      orb.add(reps.reduce((acc,x,i)=>acc+(Q.has(x)?0:1<<i),0));
    }
    for(const z of orb){check(winners.includes(z),'orbit');unaccounted.delete(z)}
    orbits.push(orb.size);
  }
  return [best,winners.length,hist,orbits,[...energies].sort((a,b)=>a-b).slice(0,2)];
}
const expected=[[16,36,{5:4,6:5,7:4},[18,18],[16,20]],
                [12,72,{5:3,6:7,7:3},[36,36],[12,24]],
                [0,288,{6:13},[],[0,48]]];
[[27],[9,3],[3,3,3]].forEach((ds,i)=>{
  const row=carrier(ds);
  check(JSON.stringify(row)===JSON.stringify(expected[i]),JSON.stringify(row));
  console.log(ds,row);
});
const p=19, inv=a=>range(p).find(x=>mod(a*x,p)===1);
for(const [a,b,want] of [[2,1,3],[0,5,9]]){
  check(mod(4*a**3+27*b*b,p)!==0,'nonsingular');
  const V=[null];
  for(const x of range(p))for(const y of range(p))
    if(mod(y*y-x**3-a*x-b,p)===0)V.push([x,y]);
  function plus(P,Q){
    if(!P)return Q;if(!Q)return P;
    const [x,y]=P,[u,v]=Q;
    if(x===u&&mod(y+v,p)===0)return null;
    const t=mod(x===u?(3*x*x+a)*inv(2*y):(v-y)*inv(u-x),p);
    const w=mod(t*t-x-u,p);return [w,mod(t*(x-w)-y,p)];
  }
  check(V.length===27&&V.filter(P=>plus(plus(P,P),P)===null).length===want,'elliptic');
}
for(let h=1;h<=6;h++){
  const n=3**h, g=(x)=>mod(4*x+1,n);
  let z=0;const reached=new Set();
  for(let j=0;j<n;j++){reached.add(z);z=g(z)}
  check(z===0&&reached.size===n,'Collatz orbit');
  for(let y=0;y<n;y+=3){
    const step=u=>range(n).find(v=>mod(v*(1+2*u)-u,n)===0);
    let v=y,len=0;do{v=step(v);len++}while(v!==y);
    let w=y,s=0;while(w%3===0&&s<h){w/=3;s++}
    check(len===3**Math.max(h-2*s,0),'projective orbit');
  }
}
```
