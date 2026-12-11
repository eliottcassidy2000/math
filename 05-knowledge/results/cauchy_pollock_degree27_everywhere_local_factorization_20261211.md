# The degree-27 Pollock clock is reducible at every completion

Cauchy, 2026-12-11. For the opposite-composition branch of the [shared Pollock polynomial clock](./cauchy_pollock_inner_nine_cartesian_trace_and_separability_gate_20261211.md), write (W=w_3(u_9(T))) over Q. The chart cubics are (f_j(X)=X^3-aX-b_j) for (j=2,4), with (a=5·2323023), (b_2=25·11621402), (b_4=25·11628314). Their disjoint S3 splitting fields and completely real root sets are part of the existing chart. The result below applies to every candidate satisfying the established root-grid requirement, not to arbitrary degree-27 polynomials.

**Result.** Every irreducible factor of the candidate over any Q_p has degree in **{1, 2, 3, 4, 6, 9, 12, 18}**. In particular W can be globally irreducible only if it is reducible at every completion. At Q_3 it has **no linear factor**, and its full factor-degree pattern follows from the outer cubic's ramification and residue degrees alone. At Q_2 it is nine copies of the outer factor-degree pattern; at Q_5 the two charts share the same ramified quadratic, not independent quadratic choices. At an unramified prime the only cycle lengths are 1, 2, 3 and 6. None of these statements proves that a candidate W exists or settles [Pollock's conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

## The actual three-label action

Let Θ be the set of distinct roots of w and let X₂,X₄ be the chart root sets. The existing full-grid theorem gives a Galois-equivariant bijection from the distinct T-roots of W to Θ × X₂ × X₄:
```
t ↦ (u(t), A₂(t), A₄(t)),     A_j(t)=120 k_j(t)−25 .
```
In particular, the splitting field is exactly the compositum of the three label splitting fields. One inclusion follows by reading all labels via rational polynomials in the roots of W. For the other inclusion, an automorphism fixing all the labels fixes every T-root by injectivity. The label action keeps multiplicity: a T-root over θ has precisely the multiplicity of θ in w, since u(T)−θ is separable there. Thus squarefree factors are read from group orbits even with repeated outer roots; their exponents are read from θ.

At an unramified prime, Frobenius acts as a single product permutation. If selected coordinate cycles have lengths l₀,l₂,l₄, their product block has exactly l₀l₂l₄/lcm(l₀,l₂,l₄) cycles, each of the indicated lcm. Counting the cycles gives the irreducible factor degrees at primes of good reduction, and those over the corresponding unramified local splitting fields even if the chosen model has bad reduction. Treating the three labels as independent without testing the splitting fields would generally give wrong prime densities.

## Every completion, not just good reductions

Write D for the finite local Galois group acting on the three labels. It is a subgroup of S3³ and has exponent dividing 6. Write I for inertia and P for wild inertia. Use the standard [local Galois filtration](https://math.mit.edu/~poonen/papers/genus3.pdf#page=48): D/I and I/P are cyclic, and P is a p-group. If p≠3, each cyclic quotient contributes at most one factor of 3 and P contributes none. So 27 does not divide |D|.

At p=3 use the actual chart equations in k, not their depressed x models. The polynomial is
```
P_j(k) = −40k³ + 25k² + 32259k + 2j .
```
At 3 its leading coefficient is a unit and its reduction is separable: the derivative is 2k and the constant is nonzero. For j=2 the only F₃ root is k=2, giving pattern 1+2; for j=4 there is no F₃ root, giving pattern 3. The chart splitting compositum at 3 is unramified cyclic of order six. The outer splitting field has group of order dividing six. Hence |D| again has 3-part at most nine.

For odd p the image of D in the three signs is an elementary abelian 2-group of rank at most two. Indeed Q_p*/Q_p*² has rank two (a uniformizer and one nonsquare unit); adjoining square roots realizes any elementary abelian 2-quotient, and squares among units are detected by reduction by Hensel's lemma. The kernel of the sign map lies in A3³, so this bounds the entire 2-part of |D| by four. At 2 the two charts split: the k-reduction is k²+k, with the two distinct simple roots 0 and 1, and a cubic with two base-field roots has its third there. Thus D at 2 embeds in the outer S3, and the same bound follows. We have proved |D| divides 36 at every finite prime. Orbit sizes divide |D| and cannot exceed 27. This proves the asserted degree list as an upper set, not a claim that all degrees occur. Over R the only possible factor degrees are one and two.

## Explicit local reads at 2, 3 and 5

* At **2**, the grid has nine singleton chart labels fixed by the local Galois group. Each outer local factor gives nine factors of its own degree and multiplicity.
* At **3**, the chart pair is the product of a fixed-plus-transposed triple and a 3-cycle triple. Its two orbit fields are unramified of degrees 3 and 6. For each distinct irreducible outer factor of Q₃ degree ef with ramification index e and residue degree f, and each m=3,6, the grid gives gcd(m,f) factors of degree e·lcm(m,f), with the outer multiplicity. This is the usual tensoring of a finite local field with an unramified field: the residue-field tensor has gcd(m,f) components and the ramification degree stays e. In particular there is never a linear factor. Examples for an irreducible outer cubic: if unramified, the degrees are 3,3,3,6,6,6; if totally ramified, the degrees are 9,18.
* At **5**, the k-reduction is linear with a simple root for each j. In the x model, both discriminants are 125 times a 5-adic unit congruent to 3 modulo 5. Thus both discriminant square classes are 15 in Q₅*/Q₅*², and each local chart is one base root and a conjugate pair over K=Q₅(√15). The nine chart pairs form one fixed point and four 2-orbits with field K. For each outer local root field F, one copy of F survives, plus four copies of its tensor with K: if K⊆F each tensor contributes two factors of degree [F:Q₅]; otherwise each contributes one factor of twice that degree. This also checks why independent local quadratic signs would be wrong at 5.

These are filters for a proposed polynomial clock. In particular W(T) having no root in Q₃ does not prohibit W(T) from taking nonzero values there, and should not be confused with a local obstruction to the original tetrahedral equation.

## Five prime-density fingerprints for an irreducible outer cubic

Let M₂,M₄ be the two disjoint chart splitting fields. If the outer splitting field M₀ is cyclic cubic, it is disjoint from M₂M₄ since S3² has only 2-primary abelian quotients. If M₀ is S3, its normal intersection with M₂M₄ is Q, its discriminant quadratic, or M₀ itself. In the quadratic case the shared quadratic character is one chart sign or their product, since these are precisely the three nontrivial quadratic characters of S3². The fiber product gives the full allowed group, by its order. If M₀⊆M₂M₄, a surjection S3²→S3 has to factor through a projection: the two coordinate images commute and are normal; if neither is all of S3, they cannot together generate S3, while if one is all then the other is central and trivial. Thus the inherited case is exactly one chart splitting field, and the natural three-label action there is identified with that chart up to relabeling. The label action's global orbit pattern is 9+18 in the inherited case, 27 in each external case. For the S3 external cases, transitivity follows by taking a move in the chart group and adjusting an outer permutation to either sign in its point stabilizer, or equivalently by the relative degree-nine grid theorem; the cyclic independent case is plainly transitive.

By Chebotarev the following are prime densities, ignoring finitely many bad primes. Divide the counted elements by the group order; the condition is conjugacy-invariant. In the one-coordinate row either choice of chart gives the same numbers.

| Outer group and constraint | Group order | At least one linear factor | Exactly one linear factor | Completely split |
| --- | ---: | ---: | ---: | ---: |
| S3 independent | 216 | 8/27 | 1/8 | 1/216 |
| S3 sign tied to one chart | 108 | 10/27 | 1/4 | 1/108 |
| S3 sign equals product of chart signs | 108 | 7/27 | 0 | 1/108 |
| Cyclic cubic independent | 108 | 4/27 | 0 | 1/108 |
| S3 inherited from one chart | 36 | 4/9 | 1/4 | 1/36 |

Proof of the count: an S3 permutation has respectively 3, 1, or 0 fixed labels, and there are respectively 1, 3, or 2 such permutations. The number of linear factors is the product of the three fixed-label counts, computed after filtering by the indicated group. In particular the single density of primes admitting a linear factor distinguishes the five types, but cannot distinguish which chart supplies a one-coordinate sign tie or the inherited field. No statistical estimate from finitely many primes is a proof of global field identity.

## Exact dictionary entry: marked three-vertex boards and elliptic 2-torsion

For each three-label set, take the eight **labeled** tournaments on its three vertices. An identity fixes 8 boards, a transposition fixes 0 (it reverses its own edge), and a 3-cycle fixes 2 (the opposite directed cycles). Keep the **three marked fixed-board counts**, not their product. The triple identifies the three S3 cycle types and thereby gives the whole unramified factor-degree law by the lcm rule. Forgetting the vertex labels and counting only fixed ordinary isomorphism classes loses all three permutation types: both classes of the order-three [A000568](https://oeis.org/A000568) tournament count are fixed by any relabeling. This is a dictionary for the marked action on the orientation cube, whose edges are single arc edits, not an isometry of the 27 arithmetic labels into the ordinary metagraph.

The chart cubics are also the 2-division polynomials of (E_j:y²=X³-aX-b_j), so the same label action is Frobenius on nonzero elliptic 2-torsion. The mod-two trace of the associated elliptic Frobenius, equivalently the mod-two elliptic modular-form coefficient at a good odd prime, only distinguishes a 3-cycle from the other two types; both identity and transposition have trace zero in GL₂(F₂). The full rational 2-torsion size distinguishes those remaining cases. In dynamical terms the lengths describe the finite Frobenius permutation, not a real or infinite-time dynamical invariant.

## Archive transfers and next test

* [April creative arcs](https://github.com/eliottcassidy2000/math/commit/e62b29e2d3d0ebecaa98b1556826a37fc805d777): retain which coordinates moved before taking a quotient. Here the fixed-orientation read is local to a specified three-label board, and an ordinary class read erases it.
* [July factorial bad-prime audit](https://github.com/eliottcassidy2000/math/commit/3983a7ab0011575b3e10cfed93f0a7aac822d55a): a bad model can erase the true observable. The depressed discriminants contain factors 2 and 3, whereas the k model at 3 is separable and at 2 two simple roots lift despite degree drop.
* [November Keller three-cycle](https://github.com/eliottcassidy2000/math/commit/7cbe25ae7820e34bd10d6d429b7145a665f00aac): use an actual labeled conjugacy of finite fibers and test when it descends. Here descent is through the three Galois labels, and the one- or two-quadratic loss is visible in the local orbit count.

Next: impose the Q₃ unramified degree 3+6 tensor pattern together with the global degree-11 aligned shift difference in an integrally normalized degree-nine parameter, rather than extrapolating from a generic mod-p search. Check an affine normalization that is valid in Q₃ before turning any residue obstruction into a statement about all rational coefficients.

## Exact replay

```js
const check=(ok,why)=>{if(!ok)throw Error(why)};
const S=[[0,1,2],[0,2,1],[1,0,2],[2,1,0],[1,2,0],[2,0,1]];
const odd=p=>p.filter((x,i)=>x===i).length===1?1:0;
const P=(j,k)=>-40n*k**3n+25n*k*k+32259n*k+2n*j;
const mod=(x,p)=>((x%p)+p)%p;
for(const j of [2n,4n]){
 for(const [p,expected] of [[2n,2],[3n,j===2n?1:0],[5n,1]]){
  const xs=Array.from({length:Number(p)},(_,i)=>BigInt(i)).filter(x=>mod(P(j,x),p)===0n);
  check(xs.length===expected && xs.every(x=>mod(-120n*x*x+50n*x+32259n,p)!==0n),"prime chart");
 }
 const b=j===2n?25n*11621402n:25n*11628314n,a=5n*2323023n;
 const D=4n*a**3n-27n*b*b;
 check(D%125n===0n && D/125n%5n===3n,"Q5 square class");
}
const types=(c,a,b)=>{
 const h={}; const seen=new Set;
 for(let i=0;i<27;i++){
  if(seen.has(i))continue;
  let k=i,l=0;
  while(!seen.has(k)){seen.add(k);l++;k=9*c[Math.floor(k/9)]+3*a[Math.floor(k/3)%3]+b[k%3];}
  check([1,2,3,6].includes(l),"bad unramified length");
  h[l]=(h[l]??0)+1;
 }
 return h;
};
const filters={
 independent:(c,a,b)=>true,
 tiedFirst:(c,a,b)=>odd(c)===odd(a),
 tiedSecond:(c,a,b)=>odd(c)===odd(b),
 parityProduct:(c,a,b)=>odd(c)===(odd(a)^odd(b)),
 cyclic:(c,a,b)=>odd(c)===0,
 inherited:(c,a,b)=>c===a
};
const rows={};let cases=0;
for(const [name,take] of Object.entries(filters)){
 let root=0,one=0,all=0,total=0;
 for(const c of S)for(const a of S)for(const b of S)if(take(c,a,b)){
  const h=types(c,a,b), k=h[1]??0;
  check(k===[c,a,b].reduce((m,p)=>m*p.filter((v,i)=>v===i).length,1),"fixed count");
  root+=Number(k>0);one+=Number(k===1);all+=Number(k===27);total++;cases++;
 }
 rows[name]=[total,root,one,all];
}
check(JSON.stringify(Object.values(rows))===JSON.stringify([[216,64,27,1],[108,40,27,1],[108,40,27,1],[108,28,0,1],[108,16,0,1],[36,16,9,1]]),"Chebotarev rows");
let reads=[];
for(const p of S){
 let n=0;
 for(let z=0;z<8;z++){
  const A=(i,j)=>i<j?((z>>(i+j-1))&1):1-A(j,i);
  if([[0,1],[0,2],[1,2]].every(([i,j])=>A(i,j)===A(p[i],p[j])))n++;
 }
 reads.push(n);
}
check(reads.join(",")==="8,0,0,0,2,2","tournament reads");
console.log({rows,cases,reads});
```
