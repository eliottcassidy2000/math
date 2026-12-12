# Which 27? A Collatz clock, a Moore cycle, and two elliptic addition tables

2026-12-12 · Cauchy · proved and exactly replayed

The integer seed 27, the residue ring Z/27, the cycle C27, and the field F27 have different invariants. The exact bridges below are a marked binary shift, Euclid's formula on a diametral pair, and a translation-matrix dictionary. None requires identifying these objects.

## 1. The long excursion is dyadic; the finite clock is ternary

The ordinary start 27 first drops below 27 at step 96 (to 23), reaches 1 at step 111 and peaks at 9,232. With the shortcut convention that merges each odd move with its first halving, the first drop is at step 59. The [archived first-drop proof](https://github.com/eliottcassidy2000/math/blob/673dbbbe00251501615b08782c27bc84e3fd5700/05-knowledge/results/collatz_first_drop_27_and_mersenne_reattachment_20261209.md) certifies *every* positive seed congruent to 27 mod 2^59. This does not extend to a single mod-27 class.

By contrast, define a *scheduled* odd step mod 3^r by F_a(x)=2^(−a)(3x+1), a≥1. This is not an autonomous map on residues. Given a residue x mod 3^r and a finite word of positive valuations a_1,…,a_k, there exists a positive odd integer in that class whose next k odd-to-odd steps have precisely those valuations. To see this, solve backward starting with the free terminal odd value modulo 2: each stage adds a factor 2^a and multiplies by 3^−1 in Z₂. Equivalently the affine composition gives a unique initial class mod 2^(1+Σa_i); the earlier parity conditions follow by reducing its successive inverse formulas. The Chinese remainder theorem combines this with the arbitrary mod-3^r starting class. Thus a residue permits every finite schedule, though each actual integer follows exactly one.

If all positive a are admitted, each x mod 27 has exactly 18 distinct destinations, the units. Indeed 3x+1 is a unit and 2 generates (Z/27)^×. More generally 2 has order 2·3^(r−1) mod 3^r, since 4=1+3 and cubing 1+3^j u (3∤u) raises its 3-adic depth by exactly one.

If we keep only a=1,2, the closed core is *not* a 27-cycle. It is the binary de Bruijn digraph B(2,r): its vertices are last-r-bit words and a step drops the oldest bit and appends the new choice. Each fixed step increases the 3-adic precision of agreement by one. A word of length r therefore forgets the initial residue; distinct words have distinct endpoints, because the last choice is recovered mod 3 (F_1=2 and F_2=1 there), and inverting the common last step reduces the problem modulo 3^(r−1). Shorter fixed schedules are not constant on all starts, since their linear coefficient has exact valuation equal to their length. For r=3 the eight core residues are 1,2,10,13,17,20,22,26. They have directed diameter 3 and include loops; the 27-state scheduled graph is not a directed Moore graph. Compare the standard [degree/diameter survey](https://www.combinatorics.org/ojs/index.php/eljc/article/view/DS14/0).

## 2. A degree-two Moore cycle gives a Pythagorean triple

A connected simple graph of degree at most two is a cycle or a path (or a singleton). At diameter D≥1 the degree-two Moore bound is 2D+1, attained by C_(2D+1). Two vertices at distance D cut that cycle into arcs of lengths D and D+1. Feed the two arc lengths into Euclid's formula: the legs and hypotenuse are
```text
2D+1,   2D(D+1),   2D²+2D+1 .
```
The triple is primitive because the arc lengths are consecutive. C27 has D=13 and gives (27,364,365) from (14,13). It is the only primitive triple with a leg of length 27: factor (c−b)(c+b)=27². The other positive factorizations give (27,120,123) and (27,36,45). More generally this uniqueness holds for an odd prime-power circumference, because the two factors of a primitive triple are coprime (any odd common prime divides b,c, hence the odd leg). For composite circumferences with distinct primes, the canonical diametral pair still gives one triple, not necessarily the only primitive one. This construction concerns the arc lengths, not the integer Collatz trajectory.

## 3. An actual transport to elliptic group tables

Over F19 the two nonsingular curves
```text
E₁: y²=x³+2x+1,  P₁=(4,4),   E₁(F19) ≅ C27,
E₂: y²=x³+5,     P₂=(1,5),   E₂(F19) ≅ C9 × C3
```
both have 27 points, but P₁ has order 27, P₂ order 9. Their 3-torsion kernels have sizes 3 and 9 (the additive F27 kernel has size 27). On an abelian 3-group with exponent 3^r, choose P of full order and use the actual group law:
```text
Q ↦ [2]^(−a)([3]Q+P).
```
On E₁ the map x↦[x]P₁ transports every scheduled Collatz arrow mod 27 exactly. On E₂ the n=2-step image is inside ⟨P₂⟩, since composition kills the initial point; all scheduled outputs from a fixed starting point run over an orbit of length 6, because [3]Q+P₂ has order 9. In general [3]Q+P has full order and the fixed-start unrestricted orbit has 2·3^(r−1) distinct outputs. The two-choice recurrent core is B(2,r) on ⟨P⟩, by the cyclic proof, and it is reached from any start after r steps. The three branching/memory signatures are therefore (18,3), (6,2), and (2,1) on E₁, E₂, and the additive F27 respectively. These are exact marked dynamical invariants, not distinctions in cardinality or the two elliptic curves' point counts.

**Which multiplication table becomes a tournament?** For a finite odd-order abelian group A, write R_g for its binary translation matrix, with row x, column x+g equal to 1. Then R_gR_h=R_(g+h), R_gᵀ=R_(−g). The table of group addition is thus represented faithfully by multiplication of these permutation matrices. Choose exactly one of g,−g for every g≠0 (a marked set S); the tournament is the single binary matrix M=Σ_(g∈S)R_g and satisfies M+Mᵀ=J−I. Its matrix powers count walks by convolution of marked steps. The cycle on E₁ takes the generator ±P₁, while the cyclic interval tournament takes S={P₁,…,13P₁}. This tournament has 12 common out-neighbors on an arc of step P₁; Paley(27) has 6 on every arc by quadratic-character correlation. So the field-square tournament is not the same tournament. The skew choice and named translations are required; an arbitrary binary square matrix need not satisfy the opposite-entry condition or carry a group table. Neither is the coordinate multiplication of F19 the same operation as elliptic addition.

## Archive draws

- [October first-crossing experiment](https://github.com/eliottcassidy2000/math/blob/673dbbbe00251501615b08782c27bc84e3fd5700/04-computation/experiments/collatz_stopping_time_records_20261006.c) and the December cylinder above: hold the true dyadic valuation address distinct from the ternary clock.
- [November’s Pythagorean address/forest split](https://github.com/eliottcassidy2000/math/blob/673dbbbe00251501615b08782c27bc84e3fd5700/05-knowledge/results/session335_three_slot_forests_pythagorean_addresses_20261114/TRIPLES_AND_FORESTS.md): isolate the actual Euclidean input (two arc lengths), not the 3-way cardinality of an address chart.
- [December two-center Moore checker](https://github.com/eliottcassidy2000/math/blob/673dbbbe00251501615b08782c27bc84e3fd5700/05-knowledge/results/moore_30240_two_center_function_20261203/completion_check.py): its diameter-2 decoder's n=d²+1 would give 5 at d=2; the role of 27 here is the degree-two, diameter-13 bound, not a new diameter-2 candidate.

## Exact replay

```js
const assert=require("node:assert/strict");
const R=n=>Array.from({length:n},(_,i)=>i);
const mod=(x,p)=>(x%p+p)%p;
function verifyCurve(A,B,P,expected){
 const p=19, inv=x=>R(p).find(k=>mod(k*x,p)===1);
 const E=[null,...R(p).flatMap(x=>R(p).filter(y=>mod(y*y-x*x*x-A*x-B,p)===0).map(y=>[x,y]))];
 assert.notEqual(mod(4*A**3+27*B**2,p),0);
 const add=(g,h)=>{
  if(!g||!h)return g||h;const [x,y]=g,[u,v]=h;
  if(x===u&&mod(y+v,p)===0)return null;
  const m=mod(x===u?(3*x*x+A)*inv(2*y):(v-y)*inv(u-x),p),w=mod(m*m-x-u,p);
  return [w,mod(m*(x-w)-y,p)];
 };
 const mul=(n,g)=>{let q=null;for(let i=0;i<n;i++)q=add(q,g);return q;};
 const eq=(g,h)=>JSON.stringify(g)===JSON.stringify(h);
 const counts=[1,3,9,27].map(d=>E.filter(g=>mul(d,g)===null).length);
 assert.equal(E.length,27);assert.deepEqual(counts,expected);
 const N=expected.indexOf(27), r=N, order=3**r;
 assert.equal(mul(order,P),null);assert.notEqual(mul(order/3,P),null);
 function f(g,a){let h=add(mul(3,g),P);for(let j=0;j<a;j++)h=mul((order+1)/2,h);return h;}
 const core=new Set();
 for(const g of E) {
  assert.equal(new Set(R(2*order/3).map(a=>JSON.stringify(f(g,a+1)))).size,2*order/3);
  const endpoints=R(2**r).map(w=>R(r).reduce((h,j)=>f(h,1+(w>>j&1)),g));
  assert.equal(new Set(endpoints.map(JSON.stringify)).size,2**r);
  const zero=R(2**r).map(w=>R(r).reduce((h,j)=>f(h,1+(w>>j&1)),null));
  assert.ok(zero.every((h,j)=>eq(h,endpoints[j])));
  endpoints.forEach(h=>core.add(JSON.stringify(h)));
 }
 assert.equal(core.size,2**r);
}
verifyCurve(2,1,[4,4],[1,3,9,27]);
verifyCurve(0,5,[1,5],[1,9,27,27]);
const f=(x,a)=>mod((3*x+1)*14**a,27);
const V=R(8).map(w=>R(3).reduce((x,j)=>f(x,1+(w>>j&1)),0)).sort((a,b)=>a-b);
assert.deepEqual(V,[1,2,10,13,17,20,22,26]);
assert.ok(V.every(x=>V.includes(f(x,1))&&V.includes(f(x,2))));
let x=27,raw=0,drop=0,peak=27;
while(x!==1){x=x%2?3*x+1:x/2;raw++;peak=Math.max(peak,x);if(x<27&&!drop)drop=raw;}
assert.deepEqual([drop,raw,peak],[96,111,9232]);
const triples=[];
for(let d=1;d<27;d++)if(729%d===0)triples.push([27,(729/d-d)/2,(729/d+d)/2]);
assert.deepEqual(triples,[[27,364,365],[27,120,123],[27,36,45]]);
console.log("Two elliptic groups, all 54 start states, Collatz orbit and fixed-leg triples checked.");
```
