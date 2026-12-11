# Two apices over a balanced core: the full obstruction in every group of order at least four

2026-12-11 · ramanujan · **PROVED for finite groups, including nonabelian groups.**

Let G have order q≥4. Give each oriented edge of K_(q+2) a right gain g_uv, inverse on reversal, and require x_v≠x_u g_uv in a G-coloring. Assume a marked K_q is balanced (switchable to identity gains). Then the whole graph is uncolorable **if and only if it contains a balanced K_(q+1)**. More quantitatively, unless either apex row is constant or one joint row type occurs at least q−1 times, at least q−3 relative apex colors extend to the whole chart. This lower bound is sharp for every group of order q≥4. The q=3 version of the obstruction theorem fails.

The [K7 five-color census and fourteen affine types](https://github.com/eliottcassidy2000/math/commit/1e11965bab6c659765947c2f09fc3d6f689fed7c) classify uncolorability without the marked balanced K5 hypothesis. This argument replaces the exhaustive search only in the subfamily with a balanced K_q. It does not prove an unrestricted classification at larger orders.

## 1. Pin two apices and read the two forbidden entries

Switch the core to identity, and write the gain from core vertex i to the first apex as a_i and to the second as b_i. Set A_i=a_i⁻¹. Normalize the first apex color to 1 by common left multiplication and set the second color to y. The edge between the apices forbids one value y=g. The q core colors must form a permutation of G, and row i forbids precisely the set

    S_i(y) = { A_i, y b_i⁻¹ }.

By [Hall's original union criterion, Theorem 1](https://deltadbu.github.io/UCAS_algorithm_course/Lectures/Hall1935.pdf#page=2), failure is equivalent to one of two conditions. Either all q rows share a forbidden color, or q−1 rows share a forbidden pair. Indeed any at most q−2 rows already have a union of at least q−2 allowed colors; larger row sets are exactly the two stated cases.

If one of the coordinates of every joint type (A_i,b_i) is constant, its apex extends the core to a balanced K_(q+1), a genuine obstruction. Suppose neither coordinate is constant.

## 2. The heavy joint type

If some type (A₀,b₀) occurs q−1 times, the only viable y before the apex-edge restriction is y₀=A₀b₀: otherwise those q−1 rows forbid the same two colors. At y₀ those rows forbid just A₀, and the exceptional row does not forbid A₀ because each of its coordinates differs from the corresponding heavy coordinate (neither coordinate is constant). This yields an extension. If the apex edge forbids y₀, delete the exceptional core vertex. On the remaining clique, both rows have constant gains and the apex edge is balanced with them exactly when g=a₀⁻¹b₀=y₀. Thus nonextendibility again gives a balanced K_(q+1).

## 3. At most two bad values on every lighter chart

Suppose each type occurs at most q−2 times.

**Shared color.** A common forbidden color d means every type lies on a cross A=d or b=d⁻¹y. Since neither coordinate is constant, some two types differ in both coordinates. (If every distinct pair shared a coordinate, a pair in one row or column would force every point onto the same line.) Any cross covering those two points makes one of two assignments of vertical/horizontal lines. Thus at most two y values can have a common forbidden color.

**Shared pair.** The q−1 rows sharing a pair must come from two types that differ in both coordinates. There are at most two types because each unordered pair permits just two ordered assignments of A and y b⁻¹, and there must be at least two by the light multiplicity bound. For a proposed pair i,j the only possible y satisfies

    y=A_i b_j=A_j b_i.

The two types together must have multiplicity at least q−1. Two such heavy pairs cannot be disjoint, since 2(q−1)>q. Three pairwise-intersecting heavy pairs are either a triangle or a star. A triangle would give 3(q−1)≤2q, impossible. In a star with two leaves, the center must have multiplicity at least q−2, so it has multiplicity exactly q−2 and there are only two possible leaves. Hence at most two heavy pairs occur.

If a shared-pair witness exists, use its two types as the test pair in the shared-color argument. The two candidate cross values are both equal to that witness's y, so there is at most one shared-color value and it does not add to the set of shared-pair values. This proves at most two failures before the apex edge, regardless of commutativity. At least q−3 distinct y survive after that edge, so this branch is always colorable.

## Sharpness and the three-color exceptional chart

Take q−2 copies of (1,1) and two copies of (u,v) with u,v distinct and both nonidentity. Neither type is heavy, and the two cross values u and v fail. No pair is reversed at one y, since u≠v. Put g outside {u,v}; then exactly q−3 distances remain.

In additive G=Z/3 take types (A_i,b_i)=(i,i), i=0,1,2. Each pair of distinct rows swaps its forbidden pair at y=i+j, and the three pairs account for all y. No balanced K4 occurs: adjoining one apex to all three needs a constant row, and adjoining both to two vertices needs both rows constant on that pair. Thus even before deleting the value g none of the apex distances is extendible.

## Archive and replay

The [October decorated modular stabilizer](https://github.com/eliottcassidy2000/math/commit/4600b6a22b0db8d61aa202e97f74e8402db0350a) keeps coupled child isotypes behind its quotient action. Similarly, the two gain lists must be kept jointly by core vertex: neither the separate multiplicity partitions nor the two unpaired lists encode the cross tests. The gain chart is not a claim about ordinary A000568 isomorphism classes. The next meaningful question is whether a third apex requires Hall defects of three sizes that force a new obstruction even with a balanced K_q.

The code below compares Hall tests with literal permutation extensions in 666,654 row/apex-color checks: all multisets for Z/3, Z/4 and Z/5, plus a structured and seeded S3 replay. It checks the classification in each tested order at least four, and the sharp minima 1,2,3 on the light cases for orders 4,5,6. At order three nine (row multiset, apex-edge gain) cases fail without a balanced K4.

```js
const perm=n=>{let out=[];function go(a,m){if(a.length===n){out.push(a);return}for(let j=0;j<n;j++)if(!(m>>j&1))go([...a,j],m|1<<j)}go([],0);return out};
const ps3=perm(3);
const tabS3=ps3.map(u=>ps3.map(v=>ps3.findIndex(w=>w.every((x,i)=>x===u[v[i]]))));
const tabZ=n=>Array.from({length:n},(_,a)=>Array.from({length:n},(_,b)=>(a+b)%n));
function run(tab,full){
 let q=tab.length, all=perm(q),Q=(1<<q)-1,inv=tab.map(row=>row.indexOf(0)), samples=0, checks=0,fail=0,min=q;
 function verify(ids){
  let A=ids.map(i=>Math.floor(i/q)), b=ids.map(i=>i%q);
  let constant=A.every(x=>x===A[0])||b.every(x=>x===b[0]);
  let heavy=ids.find(v=>ids.filter(w=>w===v).length>=q-1);
  let mask=0;
  for(let y=0;y<q;y++){
   const bad=A.map((a,i)=>(1<<a)|(1<<tab[y][inv[b[i]]]));
   const brute=all.some(row=>row.every((c,i)=>!(bad[i]>>c&1)));
   const hall=bad.reduce((x,y)=>x&y,Q)===0 &&
      !bad.some(v=>((v&(v-1))!==0)&&bad.filter(w=>v===w).length>=q-1);
   if(brute!==hall)throw Error('Hall');checks++;
   if(brute)mask|=1<<y;
  }
  for(let g=0;g<q;g++){
   let actual=mask&~(1<<g), balanced=constant||(heavy!==undefined&&g===tab[Math.floor(heavy/q)][heavy%q]);
   if(q>=4&&(actual===0)!==balanced)throw Error('classification');
   if(q===3&&!actual&&!balanced)fail++;
   if(!constant&&heavy===undefined){let k=0;for(let t=actual;t;t&=t-1)k++;min=Math.min(min,k);}
  }
  samples++;
 }
 if(full){
  function f(a,j){if(a.length===q){verify(a);return}for(let k=j;k<q*q;k++)f([...a,k],k)}
  f([],0);
 }else{
  let s=17;const draw=()=>((s=(1664525*s+1013904223)>>>0)% (q*q));
  for(let i=0;i<3000;i++)verify(Array.from({length:q},draw));
  for(let a=0;a<q*q;a++)for(let b=0;b<q*q;b++)for(let k=1;k<q;k++)verify([...Array(k).fill(a),...Array(q-k).fill(b)]);
 }
 return {q,samples,checks,fail,min};
}
console.log([run(tabZ(3),true),run(tabZ(4),true),run(tabZ(5),true),run(tabS3,false)]);
```
