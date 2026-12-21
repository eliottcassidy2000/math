# The sharp fixed fault budget for named Selfridge phase reads

This is the direct arithmetic counterpart of [the width-52 snapshot observer](weil-rule90-width52-sharp-fault-spatial-read-budget.md) and the [two-lane width-36 marked clock](nemenyi-sierpinski-catalan-reflection-reversible-nine-phase.md). The multiplier is fixed at 78,557 and the hidden input is its exponent n modulo 36. A physical read is one named guard bit at a named offset j: is p a divisor at n+j? A site is the ordered pair (p,j), with 0≤j<36; no site can be repeated. Specifically, this reads *phase*, not coverage, arbitrary cellular state, or a hidden set of omitted prime guards.

For required minimum distance D=2e+s+1, where e is the number of wrong bits and s the number of announced erasures, the optimum for **1≤D≤8** is
$$
N(D)=\frac{13D+9(D\bmod2)}2.
$$
Moreover **every** optimal fixed bank uses only single-axis tests on the 4×9 CRT board. Mixed-axis questions are strictly inefficient at these distances.

| D | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Reads | 11 | 13 | 24 | 26 | 37 | 39 | 50 | 52 |

## The two local tree costs

The periods of the seven guard bits are 2,4,3,12,18,36,9. Hence an individual test on CRT coordinates (row mod 4, column mod 9) is the membership rectangle of one residue class. The two axis hierarchies are a two-branch tree with two leaves per branch, and a three-branch tree with three leaves per branch.

In each axis, write the multiplicity of the test for a branch or a leaf as a nonnegative integer. The distance of two labels is their weighted tree-path length. For the four-label tree, each of the two within-branch leaf pairs needs total leaf weight ≥D. With even D, make every leaf weight D/2. With odd D=2u+1, equality in the two pair constraints leaves a leaf of weight ≤u in each branch, so a bank of total 2D fails across branches. Weights (u,u+1) in each branch and one branch test attain **R(D)=2D+(D mod 2)**.

For the nine-label tree, even D again allows all leaf weights D/2 and the within-branch pair sums give the lower bound **C(D)=9D/2**. For odd D=2u+1, within a branch the three leaf weights have sum at least 3u+2: all pair sums are at least 2u+1, and the weights are integers. A branch attaining 3u+2 has minimum leaf weight u. If all three branches attain this baseline, at least two branch tests are needed, since each pair of branches with such a leaf must receive a test on at least one of the two branches. With one unit beyond the overall leaf baseline there are still at least two baseline branches, requiring one branch test. In all cases there are at least two extra units beyond the baseline. Put one weight-u leaf in each branch, give the other leaves weight u+1, and test two of the three branches once. This attains **C(D)=(9D+7)/2** for odd D.

## Mixed reads cannot improve the sum

At each fixed column, the nonconstant induced row queries must cost at least R(D), even if some are inherited from a mixed query. Similarly each fixed row demands at least C(D) induced column queries. Average those costs uniformly over their nine and four fibers respectively, and add the averages. Pure row and column queries each contribute exactly one. A mod-12 question contributes at most 1/3+1/4; mod-18 at most 1/9+1/2; and mod-36 at most 1/9+1/4. The first contribution in each sum is the fraction of column fibers where it gives a nonconstant row test, and the second is the corresponding fraction of row fibers. Thus N≥R(D)+C(D), strictly if any mixed query is used. Combining independently optimal axes attains the sum and distinguishes every unequal phase pair on at least one axis. For D≤8 the needed leaf multiplicities do not exceed the physical copies (nine at period 4 and four at period 9); branch tests at periods 2 and 3 have ample copies. Above D=8 this proof still gives a lower bound but does not claim that the unrestricted tree optimum can be realized physically.

For comparison, one announced erasure needs just 13 direct arithmetic bits in this model, while the width-52 cellular snapshot required 37 sites for its fixed impulse. That distinction is access to the named residue hierarchy, not an inconsistency between the bounds.

~~~js
const ps=[[3,2,0],[5,4,1],[7,3,1],[13,12,11],[19,18,15],[37,36,27],[73,9,3]];
for(let D=1;D<=8;D++){
 const u=D>>1,o=D%2,q=[];
 const test=(p,d,r,w)=>{
  const hit=ps.find(z=>z[0]===p)[2];
  let copies=0;
  for(let j=0;j<36;j++)if((r+j)%d===hit&&copies<w){q.push([d,r,j,p]);copies++;}
  if(copies!==w)throw Error('copies');
 };
 for(let i=0;i<4;i++)test(5,4,i,u+o*(i>=2));
 if(o)test(3,2,0,1);
 for(let i=0;i<9;i++)test(73,9,i,u+o*(i>=3));
 if(o)for(const i of [0,1])test(7,3,i,1);
 if(q.length!==(13*D+9*o)/2)throw Error('cost');
 const w=Array.from({length:36},(_,n)=>q.map(([d,r])=>+(n%d===r)));
 for(let i=0;i<36;i++)for(let j=0;j<i;j++)if(w[i].filter((x,k)=>x!==w[j][k]).length<D)throw Error('distance');
}
~~~
