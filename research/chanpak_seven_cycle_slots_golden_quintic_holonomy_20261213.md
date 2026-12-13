# One seven-cycle can reach p and 7p, but the optimal Paley board cannot

The [eight-state minimum for marked board transport](https://github.com/eliottcassidy2000/math/blob/b7d86340f97f7462c21e2c2be9e7bdf8f086bb72/research/horned_exterior_minimal_tournament_state_orbit_20261213.md) is attained by Paley(7), using GL(3,2) on the labels and a stabilizer of order 21. That board is a useful *negative control* for the [Chan–Pak Hamiltonian spectrum conjecture, §6.5](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17). Retaining all its local symmetry is too restrictive for the prime slice. Retaining just the order-seven rotation works, even at the smallest possible order in that architecture.

## Rotation, slots, and an exact 63 obstruction

Let an automorphism of a tournament consist of one seven-cycle and otherwise fixed labels. Its moving support B is a homogeneous module: each fixed vertex has the same orientation to each vertex of B. Identifying B with Z/7, its internal orientation is a circulant, specified by choosing one of each ±1, ±2, ±3. Up to multiplying labels by units, there are only two choices: Paley D={1,2,4} (and its converse) and the carousel D={1,2,3} (the six other choices).

Collapse B to a marked letter *. A legal spanning word of the quotient uses every other letter once and visits * k times, never consecutively, following the directed quotient arcs. Let c_k count these words. Let V_k(B) count ordered covers of B by k nonempty directed paths. A Hamilton path of the expanded board splits into its maximal visits to B, giving the exact product rule

    H = sum_k c_k V_k(B),    c_1 = H(quotient).

The ordinary subset path recurrence and ordered-cover convolution give the following complete rows, already divided by the free order-seven rotation:

| B | V1/7 | V2/7 | V3/7 | V4/7 | V5/7 | V6/7 | V7/7 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Paley | 27 | 234 | 954 | 2160 | 2880 | 2160 | 720 |
| Carousel | 25 | 234 | 954 | 2160 | 2880 | 2160 | 720 |

Concretely, if h(S) is the number of directed Hamilton paths of the induced B[S], take C_0(empty)=1, C_0(other)=0 and C_k(S)=sum_{empty≠U⊆S} h(U) C_(k−1)(S−U); V_k=C_k(B). The replay verifies the rows for all eight labelled choices. The rotation acts freely even if a path visits the module several times, since an ordered Hamilton path fixes each label if it is fixed as a sequence.

**Consequences.** The Paley row forces 63 | H, even with arbitrarily complicated quotient outside the module. In fact H/7≡9 mod 18 by oddness of c_1. With the same exterior, switching to the carousel removes exactly 14 c_1 from H, and H/7≡7 c_1 mod 18. All the multivisit terms are unchanged. Thus an exact 7p for p≥5 prime cannot retain the Paley block, but the carousel is not subject to that obstruction. This is about a single rotating module. With two or more coupled seven-cycles the fixed-vertex argument no longer applies.

**Sharp small order.** With at most two outside vertices the quotient is transitive or a directed triangle. The transitive case yields the sole coefficient c_1=1 (a revisit would contain a cycle). In the triangle case c_1=3 and c_2=1 (the only two-visit word starts and ends with *). The resulting H/7 values are 25 or 27, or 309 or 315, all composite. Thus an H=7p prime quotient in the single-seven-cycle model needs at least ten vertices. The first two rows below attain ten, and the ordinary p count is separately realized. These are paired existence certificates, not an operator on a given p-realizing tournament.

| p | 7p (carousel) | Same exterior with Paley | Nonzero c_k |
|---:|---:|---:|---|
| 593 | 4151 | 4221 | 5, 2 |
| 827 | 5789 | 5859 | 5, 3 |
| 2113 | 14791 | 15057 | 19, 7 |
| 2297 | 16079 | 16317 | 17, 8 |
| 2531 | 17717 | 17955 | 17, 9 |

This complements the archive's [target-selected modulus-30 and induced two-vertex lifts](https://github.com/eliottcassidy2000/math/blob/5b3a4d681affd54c51cf19ad3fb6d5e626f3ea75/05-knowledge/results/forty_two_7p_plane_20261116/README.md): here the sevenfold factor is the order of a free action on paths, while selecting the quotient count remains a separate problem. The concrete next question is which primitive slot vectors land on the linear target p; in particular, can the Paley-forbidden prime lane be completed by one carousel with a four- or six-vertex marked quotient and a growing attachment? A positive answer needs actual slot vectors, not just a modular inverse.

## Projective comparison: why five gives twelve boards and seven gives eight

There is a common calculation for A₅≅PSL₂(F₅) and GL(3,2)≅PSL₂(F₇). In PSL₂(F_q) for odd q, let the labels be the points of the projective line, and look at boards with one source, chosen as infinity. The group stabilizing infinity is the square-affine group of order q(q−1)/2: it acts on the finite line by translations and square dilations. Its odd part has size q·oddpart((q−1)/2). The board stabilizer is inside it and is odd, since no involution can preserve a tournament. The odd bound is attained: take all translations and the odd-order multiplicative subgroup U of the square dilations, and orient differences by one U-coset from each negated pair of U-cosets. The pairs are disjoint since −1 is not in U. Give infinity all outgoing arcs. The smallest orbit for this source-marked projective action is therefore

    (q+1) · 2^v₂((q−1)/2).

At q=5, the projective orbit of six points doubles: the even part of the affine stabilizer reverses the pentagon orientation, and only C₅ remains, giving twelve boards. In the five-root model this is the same Borel D₁₀=N_(A₅)(C₅) and its index-two subgroup C₅. At q=7 the entire Borel is odd (order 21), and eight boards suffice; the exceptional seven-point model removes the extra label while retaining the eight board states. These orbit numbers are not Hamilton path counts, nor are they the sheet degrees of the exterior.

## An ordered five-sheet test of the archived golden quintic

The archived [golden quintic and its Calegari neighbors](https://github.com/eliottcassidy2000/math/blob/a7b958eda7d8f115836d6ee7ebc85d356eae383d/05-knowledge/results/golden_quintic_calegari_artin_neighbors_20261204/README.md) compare D₅(X)−3 and its deformation D₅(X)+X−3, where D₅(X)=X⁵−5X³+5X. The golden roots are ζ₅^j u+ζ₅^(−j)u⁻¹ for u⁵=φ². Its root group is the metabelian affine C₅⋊C₄. The deformation has group S₅ (the archived mod-2 and mod-43 checks force it); its sign-quadratic base change leaves A₅. The golden sign-quadratic is Q(√5), and its even part is only C₅⋊C₂. Thus the quadratic step has genuinely different effects in the two constructions.

An explicit discriminator is W=[[a,b],[a,b⁻¹]]. This is a law of every metabelian group and so of the golden root group. In A₅ take a=(1 2 3 4 5) and b=(1 2 3); they generate A₅ (their conjugates supply the consecutive triples), and W=(1 4)(2 3), using right-to-left composition. The [Alexander exterior's commutator recursion](https://pi.math.cornell.edu/~hatcher/AT/AT-doublepage.pdf#page=90) extends that assignment to a full A₅ quotient by [Ore's theorem](https://ems.press/journals/jems/articles/3979), so this word first registers on five sheets. At degree ≤4 every exterior action is trivial because the exterior group is perfect and S₄ is solvable. In fact the whole exterior has no nontrivial map to the golden group, not merely failure of this one test. The law comparison is about evaluating two freely chosen group elements, not identifying loops with a pair of specified Frobenius elements.

The same nonsolvable A₅ core that first appears in exterior transport is what survives the sign cut for a nonsolvable quintic. That is more precise than identifying any pentagon with the quintic obstruction. It gives no Artin or GRH result: the topology supplies finite monodromy, not the analytic nonvanishing input in [Calegari's degree-five criterion](https://www.math.uchicago.edu/~fcale/papers/S5.pdf#page=3).

## Exact replay (JavaScript)

Masks use bit j to record an arc to vertex j. The lower masks realize p independently, and the marked quotient arrays put * at vertex 0. In the upper masks the module replaces * with vertices 0,…,6.

```js
function replay() {
const check=(x,m)=>{if(!x)throw Error(m)};
const bit=(i)=>1<<i;
function ht(A) {
  const n=A.length,F=bit(n)-1,d=new Uint32Array((F+1)*n),h=new Uint32Array(F+1);
  h[0]=1;for(let i=0;i<n;i++)d[bit(i)*n+i]=1;
  for(let s=1;s<=F;s++)for(let i=0;i<n;i++){
    const z=d[s*n+i];h[s]+=z;
    if(z)for(let t=A[i]&~s;t;t&=t-1){const b=t&-t;d[(s|b)*n+31-Math.clz32(b)]+=z}
  }return h;
}
function circ(D){return Array.from({length:7},(_,i)=>D.reduce((a,j)=>a|bit((i+j)%7),0))}
function covers(A){
 const h=ht(A), F=h.length-1, row=[];let v=[1,...Array(F).fill(0)];
 for(let k=1;k<=7;k++){const u=Array(F+1).fill(0);
   for(let s=1;s<=F;s++)for(let t=s;t;t=(t-1)&s)u[s]+=h[t]*v[s^t];
   row.push(u[F]);v=u;
 }return row;
}
const ref=[1638,6678,15120,20160,15120,5040];
for(let b=0;b<8;b++){
 const D=[1,2,3].map((x,j)=>b&bit(j)?7-x:x), expected=(b===3||b===4)?189:175;
 check(covers(circ(D)).join()===[expected,...ref].join(),"path covers");
}
function replace(Q,D){
 const A=Array(Q.length+6).fill(0), C=circ(D);
 for(let i=0;i<A.length;i++)for(let j=0;j<A.length;j++)if(i!==j){
   const k=i<7?0:i-6,l=j<7?0:j-6;
   if(k===l?C[i]&bit(j):Q[k]&bit(l))A[i]|=bit(j);
 }return A;
}
function slots(Q) {
 const n=Q.length,F=bit(n)-1,tot=Array(n).fill(0);
 function go(s,last,k,left){
   if(s===F&&!left){tot[k]++;return}
   if(left&&last!==0&&(last<0||Q[last]&1))go(s|1,0,k,left-1);
   for(let j=1;j<n;j++)if(!(s&bit(j))&&(last<0||Q[last]&bit(j)))go(s|bit(j),j,k,left);
 }
 for(let k=1;k<n;k++)go(0,-1,k,k);
 return tot.slice(1);
}
const cases=[
 [593,[396,341,0,70,77,31,421,62,188],[2,8,3,5]],
 [827,[2,340,185,3,297,267,61,123,205],[8,1,3,6]],
 [2113,[334,400,442,242,289,323,150,49,200],[4,49,2,7,13,29]],
 [2297,[296,29,425,368,421,66,151,43,226],[2,32,3,7,15,29]],
 [2531,[114,440,227,309,324,336,394,57,133],[54,16,2,7,12,30]]
];
function tournament(A){
 for(let i=0;i<A.length;i++)for(let j=0;j<A.length;j++)check(i===j?!(A[i]&bit(i)):!!(A[i]&bit(j))!==!!(A[j]&bit(i)),"not a tournament");
}
const out=[];
for(const [p,L,Q] of cases){
 const U=replace(Q,[1,2,3]),V=replace(Q,[1,2,4]);[L,Q,U,V].forEach(tournament);
 for(let d=2;d*d<=p;d++)check(p%d,"prime check");
 const c=slots(Q), h=ht(L).at(-1),u=ht(U).at(-1),v=ht(V).at(-1);
 check(h===p&&u===7*p&&v-u===14*c[0]&&v%63===0,"pair");
 out.push([p,u,v,c]);
}
const mul=(a,b)=>b.map(i=>a[i]),inv=a=>a.map((_,i)=>a.indexOf(i)),C=(a,b)=>mul(a,mul(b,mul(inv(a),inv(b))));
const a=[1,2,3,4,0],b=[1,2,0,3,4];
check(C(C(a,b),C(a,inv(b))).join()===[3,2,1,0,4].join(),"A5 word");
return out;
}
console.log(replay());
```
