# All optimal complete banks at the three-primary cycle obstruction

The [complete-menu optimum](https://github.com/eliottcassidy2000/math/blob/45a36a313921b4dedafc649a900bfd1ebd602ba4/research/witt-complete-comparison-squarefree-three-prime-exact-budget.md) has one exceptional pattern: the three supports A,B,C meet pairwise but have empty triple intersection. In the complete, unit-cost, squarefree model the optimum then has n edges on n active labeled charts. **Every optimum is described below, and their number has a closed product.** This is a census of the comparison banks, not a statement about what the Lean source assumes. For the general problem with all pairs available see [Subset Interconnection Design](https://www.uni-marburg.de/de/fb12/arbeitsgruppen/algorith/paper/subset-interconnection-sidma.pdf).

Let M run over the six nonempty labels A, B, C, AB, BC, CA. Let n_M be the number of charts of exact label M, and define e_M to be the number of charts with **strictly larger** label, i.e. e_AB=e_BC=e_CA=0 and e_A=n_AB+n_CA (and cyclically). Then the number of optimal labeled banks is
`product_M (n_M+e_M)^(n_M)`,
interpreting the contribution of an empty atom as one. For example, two charts in each pair atom and no singleton charts give 64 optimal banks; one chart in each of the six atoms gives 27.

## What the unique cycle looks like

Every optimal bank is connected since each support is connected and all three overlap; with n edges it is unicyclic. The n−1 lower candidate is impossible because three connected subtrees of a tree that intersect pairwise have a common vertex (the median of three witnesses). A triangle on one representative per pair atom, with the other vertices attached inside a support, attains n.

All three supports meet the unique cycle. If one missed it, it would lie in a tree attached at one cycle vertex, say z. Both other supports must meet it there or in that attached tree. If either misses the cycle as well, then that support lies in the same attached tree, and the third intersects both inside that tree; all three restrictions there would be pairwise-intersecting subtrees. If the other two both meet the cycle, both include z and have intersecting restrictions in the attached tree, again forcing three-way intersection there. Both are contradictions. Moreover the restriction of each support to the cycle is a nonempty proper contiguous arc: attachments cannot connect two different cycle locations. Every pairwise intersection has a witness on the cycle, by projecting any off-cycle witness along its unique path to the cycle.

Two support arcs cannot meet in two disconnected pieces. In that case their two overlap pieces separate their respective exclusive pieces, so the third arc, avoiding the overlap because there is no triple intersection, cannot meet both. Consequently each of AB, BC, CA occupies one nonempty contiguous cycle block. Orient the cycle so those three blocks occur in that order. The gap between AB and BC, if nonempty, can only be B: the B arc must take the route between those blocks which avoids CA. Likewise the other gaps are C and A. Thus the unique combinatorial cycle word is
`AB+ , B* , BC+ , C* , CA+ , A*`.
An exterior vertex is attached toward the cycle by a unique parent; its label is contained in that parent's because the paths to the cycle for all its supports must stay in those supports. Conversely every cycle and rooted forest obeying these rules gives a valid optimal bank.

## Count and the independent birthday laws

Let r_M be the number of cycle vertices from atom M. For pair atoms r_M≥1; for singleton atoms r_M≥0. The choice and linear order of their cycle block contributes the falling factorial (n_M)_(r_M), with no factor for rotation or reversal because the three pair labels mark both a starting block and orientation.

For the remaining n_M−r_M vertices in that atom, allowed parents are all other members of the atom and the e_M strict-superset vertices. The r_M cycle vertices and e_M outside candidates are roots as far as this atom is concerned. The directed matrix-tree minor is (n_M+e_M)I−J of size n_M−r_M (J all ones), so the number is
`(r_M+e_M)(n_M+e_M)^(n_M−r_M−1)`
if at least one vertex remains; it is one if all are already roots. Strict upward label transitions cannot make a cycle, so these counts multiply independently by atom. Writing n=n_M,e=e_M,r=r_M, the product term telescopes:
`(n)_r(r+e)(n+e)^(n−r−1) = (n)_r(n+e)^(n−r) − (n)_(r+1)(n+e)^(n−r−1).`
This also holds at r=n with the all-roots convention for any nonempty atom. The r=0 term for a pair atom is zero; including it does not affect the sum. Summing gives (n+e)^n.

The capped sums give more than the total census: the six cycle-block lengths are **independent under a uniformly random optimal labeled bank**, and each has the exact tail
`Pr(r_M≥j) = (n_M)_j/(n_M+e_M)^j`
for 0≤j≤n_M at every nonempty atom. In a pair atom e_M=0, this is literally the probability that j independent uniform draws from that atom have had no repeat. In a singleton atom, a draw into the strict supersets also stops this counting process. This birthday law is a consequence of the uniform graph census, not a random model assumed for the input clocks.

## Exact small replay

The following checks the full optimal census against graph enumeration across all 84 relevant membership count profiles through order six, including singleton atoms on the cycle.
```js
function allCheck(){
const possible=[1,2,3,4,5,6];
function formula(N){
 const vars=[3,2,6,4,5,1], x=Array(7).fill(0);let ans=0n;
 const C=(n,k)=>{let y=1n;for(let i=1;i<=k;i++)y=y*BigInt(n-i+1)/BigInt(i);return y;};
 const F=n=>{let z=1n;for(let i=1;i<=n;i++)z*=BigInt(i);return z;};
 const go=(i,f)=>{
  if(i===vars.length){
   for(const m of vars){const w=N[m],s=x[m],d=w-s;if(!d)continue;
    let sup=0;for(const k of vars)if(k!==m&&(k&m)===m)sup+=N[k];
    f*=BigInt(s+sup)*BigInt(w+sup)**BigInt(d-1);
   }
   ans+=f;return;
  }
  const m=vars[i];
  for(let k=[3,5,6].includes(m)?1:0;k<=N[m];k++){x[m]=k;go(i+1,f*C(N[m],k)*F(k));}
 };go(0,1n);return ans;
}
const bits=(x)=>{let k=0;for(;x;x&=x-1)k++;return k;};
let checks=0;
const cases=(n,a=[],lo=1)=>{
 if(a.length<n){for(let i=lo;i<=6;i++)cases(n,[...a,i],i);return;}
 if(![3,5,6].every(x=>a.includes(x)))return;
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 let tally=0n;
 for(let z=0;z<1<<E.length;z++){
  if(bits(z)!==n)continue;let good=true;
  for(const x of [1,2,4]){
   const mask=a.reduce((m,v,i)=>m+((v&x)?1<<i:0),0);
   let seen=mask&-mask,prev=0;
   while(prev!==seen){
    prev=seen;
    for(let t=0;t<E.length;t++)if(z>>t&1){
     const [u,v]=E[t], pair=(1<<u)|(1<<v);
     if((pair&mask)===pair&&(seen&pair))seen|=pair;
    }
   }
   if(seen!==mask){good=false;break;}
  }
  if(good)tally++;
 }
 const N=Array(7).fill(0);for(const m of a)N[m]++;
 if(tally!==formula(N))throw Error([a,tally,formula(N)].join(","));
 checks++;
};
for(let n=3;n<=6;n++)cases(n);
return checks;
}
if(allCheck()!==84)throw Error("census");
```

The complete pair menu is essential in the matrix-tree step. Sparse allowed pairs break the internal complete parent choice, and the recent three-support hardness reduction applies there. The cycle word also relies on exactly three supports with no triple atom; it is not a general many-support normal form.
