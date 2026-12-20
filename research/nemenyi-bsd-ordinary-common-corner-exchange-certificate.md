# A common-corner certificate for structured ordinary jet charts

**Proved for the ordinary scalar block.** The [multiplace residue-tree formulation](https://github.com/eliottcassidy2000/math/blob/c98b6dd338a59878760f19682743cd0d457abd3d/research/shannon-bsd-residue-tree-greedy-two-chart-flow-three-chart-matching.md) allows arbitrary supplied labels, so three charts can encode arbitrary hypergraph matching. The actual [ordinary-jet Vandermonde formula](https://github.com/eliottcassidy2000/math/blob/226049ebb4ec6f1e13734dd7b642cd0937c3df7c/research/lagrange-bsd-jet-smith-p-adic-residue-tree.md) has consecutive optional labels, fixed predecessor labels, and a linear slope. In that setting there is a sharp, efficient test for whether the *same named extreme corner* is optimal in every prime chart separately.

Fix shortening power \(k\), jet length \(r\), minor size \(d\) and write \(t=\min(k,r-d)\), \(F=k-t\). Shift all labels by \(-F\). The forced labels are \(A=[-F,-1]\) and the optional labels are \(B=[0,t+d-1]\); select \(t\) optional labels. Let
\[
E_p(S)=\sum_{\{b,c\}\subseteq A\cup S}v_p(b-c)-u_p\sum_{z\in S}z.
\]
Here \(u_p\) is the congruence order in the scalar \(p^{u_p}+g\), so terms constant in \(S\) have been suppressed. Put \(C=[d,t+d-1]\), the extreme corner. For a given prime the corner is optimal exactly if each \(x\in C\), \(y\in B\setminus C\) satisfies
\[
u_p(x-y)\ \ge\
\sum_{z\in(A\cup C)\setminus\{x\}}
  [v_p(x-z)-v_p(y-z)].
\]
Thus the least positive integer slope is the ceiling of the largest exchange ratio, or one if the ceiling is smaller. The inequalities must hold prime by prime for a common corner; a weighted sum of the inequalities is not the same certificate. This does not find an arbitrary common minimizer when the corner fails.

## Why one exchange suffices within a chart

More generally fix a rooted residue tree on the optional labels, arbitrary additive leaf costs, and convex occupancy costs at the nodes. The interaction with the forced prefix is additive, so it changes only the leaf costs. For equal-sized sets \(S,T\) and \(x\in S\setminus T\), go up the tree from \(x\) to the first node whose \(S\)-occupancy minus \(T\)-occupancy is nonpositive. On the branch below it toward \(x\), every difference is positive. That node has a negative-difference child on a different branch; descend through negative-difference children until reaching \(y\in T\setminus S\).

Exchange \(x,y\) simultaneously between the two sets. At a positive node on the \(x\)-branch, the exchange transfers one occupancy unit from the larger to the smaller count; at a negative node on the \(y\)-branch it does the same in the other direction. Convexity ensures the sum of the costs cannot rise, and leaf costs cancel exactly between the two sets. For a binomial node charge \(\binom{n}{2}\), the decrease at a differing node is its absolute occupancy difference minus one.

Suppose \(S\) admits no improving one-leaf exchange. Choose a global minimizer \(T\) with largest overlap with \(S\). If they differ, the exchange above cannot make \(S\) cheaper, so it makes \(T\) no more expensive while increasing overlap, contradiction. The same exchange also proves the matroid base-exchange axiom for the family of optimal subsets of any single chart: both costs must stay minimal under the simultaneous exchange. This strengthens the nested-size greedy rule in a different direction: it compares actual optima of the *same* size. The proof is not for a sum of arbitrary distinct residue trees, since an exchange chosen in one tree can be wrong in the other.

## Small exact boundaries

- In two jets with \(d=1\), the corner is optimal iff \(u_p\ge v_p(k)\). At \(k=4,u_p=1\), the 2-adic minimizing optional label is 0 and the 3-adic one is 1, both uniquely. Thus actual structured ordinary jet charts can already lack a common witness at two places even though the optimal weighted compromise is a flow problem.
- In three jets, for \(k=p^m\ge2\) and either \(d=1\) or \(2\), the least slope is \(\max(1,\lceil(m-\mathbf1_{p=2})/2\rceil)\). The decisive swap is \(x=2,y=0\): its gain before slope is \(m-v_p(2)\), traversing two labels. The adjacent swap has gain \(-v_p(2)\). These formulas follow by cancelling the factorials of the forced block and retaining the single other selected label when \(d=1\). In particular at \(p=3,k=27,u_p=1\), the adjacent boundary looks safe but the two-step exchange improves cost by one. The shared number 27 is the same three-rung prime-power indexing as the [27/9/3 runner clock](https://github.com/eliottcassidy2000/math/blob/af5883368905d7d43530cb9224b5b6d4546f53dc/04-computation/lrc_ramification_tower_cbx6.py), not an equivalence of states.

The sidecar is the exchanged pair's identity, analogous to the [archived marked-column divisor board](https://github.com/eliottcassidy2000/math/commit/6f13d1fb9b890e3cdd1a7ca277d3f675f0461591). The comparison supplies an ordinary common witness where it passes; it does not construct a common mixed-family source or verify the Chapter 15 endpoint.

## Exact replay

8,064 exhaustive subset-to-corner comparisons:

```js
const P=[2,3,5,7,11,13];
const val=(p,n)=>{let z=0;while(n%p===0){z++;n/=p}return z};
const fv=(p,n)=>{let z=0;while(n){n=Math.floor(n/p);z+=n}return z};
function options(k,r,d,u=1){
 const t=Math.min(k,r-d),F=k-t,B=t+d, vals=P.map(p=>Array.from({length:B},(_,j)=>fv(p,F+j)-fv(p,j)-u*j));
 let W=P.map(()=>[]),best=P.map(()=>Infinity);
 function go(i,S,c){
  if(S.length===t){
   for(let h=0;h<P.length;h++){if(c[h]<best[h]){best[h]=c[h];W[h]=[]}if(c[h]===best[h])W[h].push(S.join(','))}
   return;
  }
  for(let j=i;j<=B-t+S.length;j++){
   const z=c.map((a,h)=>a+vals[h][j]+S.reduce((s,x)=>s+val(P[h],j-x),0));
   go(j+1,S.concat(j),z);
  }
 }
 go(0,[],P.map(()=>0));
 return {W,best};
}
let n=0;
for(let r=2;r<=8;r++)for(let k=1;k<=16;k++)for(let d=1;d<r;d++)for(let u=1;u<=3;u++){
 const t=Math.min(k,r-d),F=k-t,B=t+d,C=Array.from({length:t},(_,j)=>d+j);
 const {W}=options(k,r,d,u);
 for(const [h,p] of P.entries()){
  let stable=true;
  for(const x of C)for(let y=0;y<d;y++){
   let gain=fv(p,F+x)-fv(p,x)-fv(p,F+y)+fv(p,y);
   for(const z of C)if(z!==x)gain+=val(p,Math.abs(x-z))-val(p,Math.abs(y-z));
   if(gain>u*(x-y))stable=false;
  }
  if(stable!==W[h].includes(C.join(',')))throw Error('corner');
  n++;
 }
}
console.log(n);
```
