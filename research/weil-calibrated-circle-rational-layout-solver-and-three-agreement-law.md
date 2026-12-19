# Three surviving agreements and an exact layout solver for calibrated circle reads

In [the surplus-reference formula](https://github.com/eliottcassidy2000/math/blob/527bca2550e9a3d14da04b7e0b2950d85a59da38/research/tournament-clock-calibrated-noise-extra-references.md), normalize the circle to circumference 2. With N distinct anchors and k=N−2t−e surviving agreements, optimize
`g=min(L_k/2,D_(k−1))`, so the fixed-layout first-order rounding coefficient is `1/sinh(a g)` for physical circumference 2a. We fill the k=3 odd-N regime, and give an exact rational solver including the distinction between a maximum and a supremum.

## Three agreements: every odd number of anchors

For every odd N=2r+1, k=3 has optimum **2/(N+1)**. Delete one vertex of a regular (N+1)-gon: every three-anchor arc has length at least 4/(N+1), and an antipode has at most one other reference at distance less than 2/(N+1).

For the upper bound suppose g>1/(r+1). Every two-gap span is at least 2g. If r is even, every r-gap span is at least rg>1−g. Its complement contains an r-gap span and hence each r-gap span is also at most 2−rg<1+g. From any anchor the two distinct anchors r steps away in opposite directions therefore lie strictly within g of its antipode. This contradicts D_2≥g.

If r is odd, all (r+1)-gap spans exceed 1, so every r-gap span is less than 1. To avoid two other anchors strictly within g of an antipode, each anchor must be incident to an r-step span of length at most 1−g. The r-step edges form an odd cycle because gcd(r,2r+1)=1. An edge cover of an odd cycle has two incident selected edges. These two short spans cover 2r consecutive gaps and leave one gap of length at least 2g. An r-gap span starting at this large gap can pair its remaining r−1 gaps, giving length at least (r+1)g>1, a contradiction.

## Arbitrary k: a finite rational optimization

Let l=k−1, order the anchors x_i, and extend x_(i+N)=x_i+2. All consecutive l-gap spans must be at least 2g. For each anchor i, record the last forward index j_i with x_(j_i)−x_i≤1−g, including i itself in the list. For the test D_l≥g, the open antipodal window (1−g,1+g) must contain at most l−1 other anchors. It is enough to enforce
```
x_(j_i) − x_i ≤ 1 − g
x_(min(j_i+l,i+N)) − x_i ≥ 1 + g.
```
In the forward direction take the actual last index; in the reverse direction a recorded index need only satisfy these inequalities, which guarantee the open-window count even if the cut is not the last possible one. The actual cuts are nondecreasing, with j_(i+N)=j_i+N. Thus we may enumerate only nondecreasing index lists with i≤j_i≤i+N−1 and j_(N−1)≤j_0+N.

For any fixed cut list, the conditions and nonnegative gaps become inequalities of the form `x_v−x_u≤A−B g` with integer A and B in {0,1,2}; periodic lifts only change A by even integers. This graph is feasible exactly when every simple directed cycle has nonnegative length: summing the inequalities proves necessity, and shortest distances from a common additional source prove sufficiency when there is no negative cycle. A simple cycle uses at most N edges. Therefore the best g in the closure is rational with denominator at most 2N. A layout that allows coincident anchors produces the same supremum for distinct anchors: decrease g a little, making both cut inequalities and the span constraints slack, then perturb to positive gaps.

**Attainment** is a separate exact decision. At g=p/q, demand gap at least 1/[q(N+1)]. A simple cycle with strictly positive total slack before this extra gap condition has slack at least 1/q and uses at most N gap edges, so stays nonnegative. A zero-slack cycle containing a gap edge obstructs *every* positive common gap; all others are unchanged. Checking this one rational positive clearance is therefore equivalent to existence of a distinct-anchor maximizing layout.

### First nontrivial unattained example

At N=6, k=4 the supremum is 1/2. The arc average gives the upper bound. Repeat the gap pattern (h,h,δ), where h=(1−δ)/2 and 0<δ<h: every three-gap span is one, and an antipode has no more than two anchor distances strictly below h, giving g=h. At exact equality, all three-gap sums would be one by the same average, so the gaps repeat a triple. Each antipode is itself an anchor. Its two neighboring gap lengths cannot both be below 1/2: together with that antipodal anchor they give three other references inside the open forbidden window. Thus at least two of the three repeating gaps must be at least 1/2, leaving no room for a positive third gap. The result concerns optimization of the fixed-bank leading coefficient; it does not assume a uniform small-noise expansion over collapsing layouts.

### Exact same-parity supplementary census

The replay covers k=3,…,N−1 of the same parity through N=13. Odd-N k=3 also follows from the general proof. Multiply the normalized values below by a for physical distances; the last column means attained with distinct anchors.

| N | k | Optimal g or supremum | Attained |
|---:|---:|---:|:---:|
| 6 | 4 | 1/2 | no |
| 7 | 3 | 1/4 | yes |
| 7 | 5 | 1/2 | yes |
| 8 | 4 | 1/3 | yes |
| 8 | 6 | 3/5 | yes |
| 9 | 3 | 1/5 | yes |
| 9 | 5 | 3/7 | no |
| 9 | 7 | 2/3 | no |
| 10 | 4 | 3/11 | yes |
| 10 | 6 | 1/2 | no |
| 10 | 8 | 2/3 | yes |
| 11 | 3 | 1/6 | yes |
| 11 | 5 | 1/3 | yes |
| 11 | 7 | 1/2 | yes |
| 11 | 9 | 5/7 | no |
| 12 | 4 | 1/4 | no |
| 12 | 6 | 2/5 | no |
| 12 | 8 | 4/7 | yes |
| 12 | 10 | 3/4 | no |
| 13 | 3 | 1/7 | yes |
| 13 | 5 | 2/7 | yes |
| 13 | 7 | 5/11 | no |
| 13 | 9 | 3/5 | yes |
| 13 | 11 | 3/4 | yes |

Archive lenses: [exact vs noisy traces](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/archive-notes.md) separates the fixed-bank coefficient from exact identification; [period versus residue alias](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/archive-notes.md) motivates marking the *physical* antipode on the twice-long circle; [shared-witness probes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) motivates one set of anchor positions meeting every cut simultaneously.

```js
function design(N,k){
const l=k-1;
function make(from,to,C,S){
 const qf=Math.floor(from/N),qt=Math.floor(to/N);
 return [from%N,to%N,C+2*(qf-qt),S];
}
const basic=[];
for(let i=0;i<N;i++){
 basic.push(make(i+1,i,0,0),make(i+l,i,0,2));
}
function fair(p,q,strict=false){
 if(strict){p*=N+1;q*=N+1;}
const E=basic.slice(), picks=[];
function feasible(){
 const d=new Int32Array(N);
 for(let t=0;t<N;t++){
  let change=false;
  for(let h=0;h<E.length;h++){const [i,j,A,B]=E[h];const c=d[i]+A*q-B*p-(strict&&h<2*N&&h%2===0?1:0);if(c<d[j]){change=true;d[j]=c;}}
  if(!change)return [...d].map(y=>y-d[0]);
 }
 return null;
}
if(!feasible())return null;
function dfs(i,prev,first){
 if(i===N){const y=feasible();return y?{y,picks:picks.slice()}:null;}
 const last=i?Math.min(i+N-1,first+N):N-1;
 for(let j=Math.max(i,prev);j<=last;j++){
   E.push(make(i,j,1,1),make(Math.min(i+N,j+l),i,-1,1));picks.push(j);
   if(feasible()){const hit=dfs(i+1,j,i?first:j);if(hit)return hit;}
   E.length-=2;picks.pop();
 }
 return null;
}
return dfs(0,0,0);
}
const fractions=[];
for(let q=1;q<=2*N;q++)for(let p=0;p<=q;p++)if(p*N<=l*q)fractions.push([p,q]);
fractions.sort((a,b)=>a[0]*b[1]-a[1]*b[0]);
const cand=fractions.filter((x,i)=>!i||x[0]*fractions[i-1][1]!==x[1]*fractions[i-1][0]);
let L=0,R=cand.length;
while(L+1<R){const M=(L+R)>>1,[p,q]=cand[M];if(fair(p,q))L=M;else R=M;}
const [p,q]=cand[L],answer=fair(p,q);if(!answer)throw Error("no layout");
return {N,k,p,q,answer,strict:fair(p,q,true),candidateAbove:cand[R]??null};
}
const table=[[6,4,1,2,false],[7,3,1,4,true],[7,5,1,2,true],[8,4,1,3,true],[8,6,3,5,true],[9,3,1,5,true],[9,5,3,7,false],[9,7,2,3,false],[10,4,3,11,true],[10,6,1,2,false],[10,8,2,3,true],[11,3,1,6,true],[11,5,1,3,true],[11,7,1,2,true],[11,9,5,7,false],[12,4,1,4,false],[12,6,2,5,false],[12,8,4,7,true],[12,10,3,4,false],[13,3,1,7,true],[13,5,2,7,true],[13,7,5,11,false],[13,9,3,5,true],[13,11,3,4,true]];
for(const [N,k,p,q,strict] of table){
 const a=design(N,k);
 if(a.p*q!==a.q*p||Boolean(a.strict)!==strict)throw Error("wrong layout census");
}
```
