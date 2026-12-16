# One three-scale incidence can improve, not just preserve, the Petersen class test

Use the [Petersen class-test contract](https://github.com/eliottcassidy2000/abstract-structures/blob/2628fc834b3807f3c9c09bfedfa585147532cab8/abstract-concepts/three-to-five-moore-pentagon-edge-read-fault-budget.md): one hidden vertex, class A or B given by the two pentagons, a distinct incidence read for each physical query, at most one wrong reply. Substitute a known three-vertex incidence for one edge, or add it as a new report. This is a local answer to the [literal third-strip exclusion](https://github.com/eliottcassidy2000/math/blob/a9ba8957ee08017ea4ec5b79aad9880b48dec6c1/research/collatz-petersen-third-strip-exclusion-through-32.md). It does not assert that a low-wrap placement supplies all other incidences or that raw table parities have a common baseline.

## Exact budgets

For all 120 possible triples, and for all choices of which edge is replaced:

| Modification | Fixed cost 7 | Fixed cost 8 | Adaptive cost 6 | Adaptive cost 7 |
|---|---:|---:|---:|---:|
| add triple | 10 | 110 | 20 | 100 |
| replace a spoke | 50 | 550 | 100 | 500 |
| replace a rim edge | 40 | 1160 | 100 | 1100 |

There are no other costs in this family. Feedback takes six exactly when the triple is monochromatic and the deleted edge, if any, is **not on that class's rim**. Thus a genuine three-scale probe does not merely preserve the eight-read bound; a mixed-class triple still reduces the adaptive worst case to seven, provided it is the only alteration to the abstract bank and its full support is known.

### If the third strip contaminates an existing edge

Require the new triple to contain both ends of the deleted edge, as in the actual third-strip question. **All 120 such replacements cost exactly seven adaptive reads.** Six is impossible under the criterion above: a contaminated spoke produces a mixed triple, and a monochromatic contaminated rim deletes an edge on its own class. Exactly 20 such replacements cost seven fixed, and the other 100 cost eight. For a deleted rim edge, choose either of the two rim edges disjoint from it to be the sole surviving edge used on that class; the complement of that chosen edge is the triple. A deleted spoke gives none. The six-read cases are genuinely redesigned queries, not third-strip contaminations.

## Fixed-cost proof

Without using the triple, take one full rim and a three-edge cover of the other. This remains available if a spoke is deleted; if a rim edge is deleted take the other rim in full and cover the damaged pentagon (now a path on five vertices) with three edges. Thus eight always suffices.

For seven, sum cross-class distances just over the five spoke pairs. They must sum to at least 15. Every rim read contributes two, each spoke zero, and the triple at most three. Six can never suffice. Seven demands six rim reads plus a triple meeting three different paired indices, and every spoke-pair distance exactly three. Write A_i and B_i for the word weights at the ends of spoke i, including the triple if queried. Then A_i+B_i=3. For arbitrary opposite-class i,j, their distance is A_i+B_j−2 if both are in the triple and A_i+B_j otherwise, since the six rim reads are monochromatic. So A_i≥A_j for every ordered i,j, and all weights A_i are equal. Both classes cannot meet the triple, or an opposite-class distance would fall to one. Suppose the triple lies in A. Then the B rim must have constant degree, hence either zero or two, since a 5-cycle has no perfect matching. Zero would require all A weights three, impossible at the two A vertices outside the triple. Thus B uses all five rim edges and the one remaining rim edge joins the two A vertices **outside** the triple. Conversely this bank gives weights one and two with disjoint cross-class supports. This unique seven-read bank survives exactly when its single rim edge and other full rim remain. The 5 eligible triples in each class and their available deletions give the fixed table above.

## Exact feedback replay

The recurrence keeps the masks of hypotheses with no error and exactly one error; it tries each unused report and both replies. Constant-class states terminate, and an ambiguous state with no reads left fails. The replay checks the simple six-read criterion, and certifies all lower bounds through five or six as appropriate. It suffices to visit one representative under rotations, reflection and the class swap i↦2i mod 5, which preserve the two pentagons and the spokes. The code checks that the 104 orbits cover all 1920 choices.

```js
const E=[];
for(let i=0;i<5;i++)E.push((1<<i)|(1<<((i+1)%5)),
   (1<<i)|(1<<(i+5)),(1<<(i+5))|(1<<(5+(i+2)%5)));
const perms=[];
for(const e of [1,-1])for(let a=0;a<5;a++)for(const sw of [0,1])
 perms.push(Array.from({length:10},(_,i)=>{
   const j=(e*i+a+20)%5,s=+(i>=5);return sw?2*j%5+5*(1-s):j+5*s;
 }));
const mv=(m,p)=>p.reduce((x,j,i)=>x|((m>>i&1)<<j),0);
function win(Q,d){
 const memo=new Map();
 function f(q,x,y,d){
   const z=x|y;if(!(z&31)||!(z&992))return true;if(!d)return false;
   const k=((q*1024+x)*1024+y)*16+d;if(memo.has(k))return memo.get(k);
   let left=q,res=false;
   while(left){
     const i=31-Math.clz32(left&-left);left&=left-1;
     const s=Q[i],w=q^(1<<i);
     if(f(w,x&~s,(y&~s)|(x&s),d-1)&&f(w,x&s,(y&s)|(x&~s),d-1)){
       res=true;break;
     }
   }
   memo.set(k,res);return res;
 }
 return f((1<<Q.length)-1,1023,0,d);
}
const seen=new Set();
let cases=0;
for(let e=0;e<=15;e++)for(let t=1;t<1024;t++){
 if(t.toString(2).replaceAll("0","").length!==3||seen.has(1024*e+t))continue;
 for(const p of perms){
   const i=e===15?15:E.indexOf(mv(E[e],p));if(i<0)throw Error("symmetry");
   seen.add(1024*i+mv(t,p));
 }
 const Q=E.slice();if(e===15)Q.push(t);else Q[e]=t;
 const mono=!(t&31)||!(t&992);
 const six=mono&&(e===15||e%3===1||
     ((E[e]&31)&&(t&992))||((E[e]&992)&&(t&31)));
 if(win(Q,5)||win(Q,6)!==Boolean(six)||!win(Q,7))throw Error([e,t]);
 cases++;
}
if(cases!==104||seen.size!==1920)throw Error("coverage");
```

The [tetrahedral sign decoder](https://github.com/eliottcassidy2000/math/blob/cedf7055d94ffce1c82f723c2e4cc4d769c8962b/research/weil-moore-tetrahedral-five-distinct-holonomy-reads.md) protects a marked decision by disjoint reconstructions; the [Prouhet moment read](https://github.com/eliottcassidy2000/math/blob/a896e00ec4e3ebce4686b8012f2f8ef88f393929/research/collatz-slope-one-wheel-lifts-to-ordered-moments.md) distinguishes incidence from recovered position; the [noisy interval stabbing rule](https://github.com/eliottcassidy2000/math/blob/498606aaa770c35cf1fce01e3f6f597de7de6226/research/collatz-one-wrap-table-noisy-fixed-bank-greedy.md) prices physical hits only after the allowed support is specified. Here the known third incidence can be useful, rather than an automatic error. The literal next step is to enumerate the **full** supports and baselines of the surviving strip templates; several simultaneous substitutions are outside this one-triple theorem.
