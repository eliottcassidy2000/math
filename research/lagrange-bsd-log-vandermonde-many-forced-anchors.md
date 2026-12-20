# At many forced anchors, each marked interval still has two corners

The [two-corner all-prime theorem](https://github.com/eliottcassidy2000/math/blob/5fe7da87a637e4985ee9a99c967d754dfe8fa051/research/bsd-log-weighted-all-prime-ferrers-two-corners.md) minimizes logarithmic Vandermonde minus a linear height on consecutive labels with a forced prefix. Replace the prefix by **arbitrary forced labels**, and prescribe the count in each intervening interval. An exact two-corner statement survives in *each* interval. This is not the same as two globally extreme sets.

More generally, take a finite integer interval, a nonempty prescribed set of anchors, and a specified number of chosen integers in every complementary interval. Minimize
```
   sum_(x<y chosen) φ(y−x) − sum_(x chosen) λ_interval(x)·x,
```
where φ is strictly increasing and strictly concave on positive arguments; a different linear reward slope is allowed in each interval. Anchor contributions to the reward are fixed. **Every** minimizer places the selected integers of each complementary interval consecutively against one end of that interval. The end can change from interval to interval, and it is not generally legitimate to fix it without considering the other intervals. Without prescribed counts, this conclusion still holds for the counts of any global minimizer. For a consecutive host with no anchors the single interval is the no-prefix case of the original theorem (at zero reward, translates of a packed block tie).

**Proof for one interval with arbitrary exterior labels held fixed.** Let the open interval be (a,b), where a or b can be an unused sentinel. Choose t integers and let d=b−a−1−t be the slack. When t=0 or d=0 there is nothing to prove. The shift coordinates of the sorted positions form a chain simplex as in the prefix theorem. Its vertices have c low positions, then t−c high positions, separated by the whole slack at one cut. The objective is strictly concave on this simplex: the adjacent differences detect all internal gap changes, and an actual exterior anchor detects translation. Thus any minimizer is a vertex.

Let f(m)=φ(m+d)−φ(m)>0, strictly decreasing in m. Moving from vertex c to c+1 moves exactly one site from a+c+1+d down to a+c+1. The contribution of the internal sites to the (c)-th forward difference is
```
   sum_(m=1..t−c−1) f(m) − sum_(m=1..c) f(m).
```
From c to c+1 this forward difference decreases by f(t−c−1)+f(c+1). The fixed exterior sites can only make the forward difference increase, but by strictly less than this same sum: on the left at most one site occurs at each distance m≥c+1, so the increase is bounded by the telescoping sum of f(m)−f(m+1); on the right use each m≥t−c at most once and sum f(m−1)−f(m). Finiteness and strictly decreasing f makes both bounds strict. The linear reward adds the same constant to each forward difference. Consequently the objective over cut vertices is strictly concave in c, and its minimum occurs at c=0 or c=t. Freeze the exterior of each interval in a global minimizer and apply this argument.

**What the marked ends do.** In the host 0,…,6 force 3 and choose one point on each side. With φ=log and zero height, the four end choices have Vandermondes 12,54,2,12, respectively in the order (left-left,left-right,right-left,right-right). The unique optimum {2,3,4} is neither global extreme, so the multi-interval hypothesis changes the solution. The exact residual binary problem has positive mixed differences: two intervals with positive slacks u,v and a baseline cross distance g contribute log[g(g+v−u)/((g+v)(g−u))]>0 to the mixed difference for log. Thus the theorem leaves a genuinely coupled binary optimization; ordinary submodular minimization cannot simply be substituted in the original orientation. For m nontrivial intervals with fixed counts, enumeration falls to at most 2^m sets instead of enumerating every Ferrers position.

The [residue-tree chart](https://github.com/eliottcassidy2000/abstract-structures/blob/8e8ec732c10e5b6714c33686cff53f60ac8d3898/abstract-concepts/ferrers-smith-jets-residue-tree.md) distinguishes an actual common witness from unrelated local minimizing shapes. The numerous anchors play the same role here: the packing lemma is local **with those labels fixed**, and the remaining orientations must still be matched jointly. Nothing here establishes the actual endpoint or transfer used in the BSD manuscript.

**Exact replay.** The code compares rational scores equivalent to log-Vandermonde minus lambda times the height for lambda∈{−log 3,−log 2,0,log 2,log 3}. It checks all minimizers in 50,730 anchor/count/reward fixtures (257,250 tested choices).
```js
function verifyAnchors(){
const sub=(lo,hi,n)=>{if(!n)return [[]];if(hi-lo+1<n)return [];const out=[];for(let a=lo;a<=hi-n+1;a++)for(const t of sub(a+1,hi,n-1))out.push([a,...t]);return out};
const choices=A=>A.reduce((S,C)=>S.flatMap(s=>C.map(c=>s.concat(c))),[[]]);
const V=A=>A.reduce((x,y,j)=>A.slice(0,j).reduce((v,z)=>v*BigInt(y-z),x),1n);
const score=(A,g)=>{const s=A.reduce((x,y)=>x+y,0);return g>0?[V(A),BigInt(g)**BigInt(s)]:g<0?[V(A)*BigInt(-g)**BigInt(s),1n]:[V(A),1n]};
let n=0,words=0;
for(let h=3;h<=10;h++)for(let m=1;m<=Math.min(3,h-1);m++)for(const forced of sub(0,h-1,m)){
 const R=[-1,...forced,h],C=R.slice(1).map((b,i)=>b-R[i]-1);
 for(const K of choices(C.map(c=>Array.from({length:c+1},(_,x)=>[x])))){
  const P=K.map((k,i)=>sub(R[i]+1,R[i+1]-1,k));
  const T=P.map((x,i)=>{const k=K[i];if(!k)return [[]];return [x[0],x.at(-1)].filter((a,j)=>!j||a.join()!==x[0].join())});
  const corners=new Set(choices(T).map(s=>s.join()));
  const S=choices(P);
  for(const g of [-3,-2,0,2,3]){
   let best=null,out=[];
   for(const l of S){const a=forced.concat(l).sort((a,b)=>a-b),s=score(a,g);
    const cmp=best?s[0]*best[1]-best[0]*s[1]:-1n;
    if(cmp<0n){best=s;out=[]}
    if(cmp<=0n)out.push(l.join());
   }
   if(out.some(x=>!corners.has(x)))throw Error([h,forced,K,g,out]);
   n++;words+=S.length;
  }
 }
}
return {n,words};
}
const z=verifyAnchors();
if(z.n!==50730||z.words!==257250)throw Error(JSON.stringify(z));
```
