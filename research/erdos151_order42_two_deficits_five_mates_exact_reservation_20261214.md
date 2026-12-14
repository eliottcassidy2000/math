# Order 42: six link edges suffice at an untouched degree-nine center

**Restricted theorem for Erdős #151.** Let a graph of order 42 and maximum degree nine have an untouched degree-nine center v. There is a safe ten-set if its link has at least six edges, or has five edges and total ambient degree deficit at least two across its nine parents. The five-edge link with zero or one deficit, the all-touched case, and unrestricted Erdős #151 remain open.

Use the [effective-contact test](https://github.com/eliottcassidy2000/math/blob/b1068122927f441e48630465f3df4e8e3d81d5ea/research/erdos151_triangle_free_link_effective_contact_gate_20261214.md). With 32 outsiders and at most 60 crossing contacts, its weaker credit 36 clears six or more simple mates; at most 59 clears everything. There are at least four simple mates by the total contact supply, so only four and five simple mates remain. The exact two-contact counts are at least 28 and 26, respectively. At w=4 all other outsiders are exact and the 60 contacts are saturated. The baseline five-edge link is a three-vertex path and three independent edges. The same credit 36 applies to six link edges at zero deficit; the final section covers all those links too. Work in the actual host, not an induced graph chosen to alter crossing counts.

## Charge actual pairs after reserving their two endpoints

Write H for the simple support graph, F for the free-edge graph among the mates, and h=|E(H)|. A support here is any outsider with exactly two contacts, regardless of their free status. Both H and F are triangle-free, H⊆F, and H contains no K_(2,3). By the pinned [mixed-wedge DP](https://github.com/eliottcassidy2000/math/blob/3b62ab1508ec736d287f61ce943ecac240142723/04-computation/erdos151_order43_mixed_wedge_dp.js) (`maximum(5,-1)`, exact-two lower bound 26), the only possible nonnegative margins at w=5 have h=4,5. At w=4 an empty H would require 21 distinct mixed pairs on 4×5 sites, impossible, and at most four simple supports are possible.

For each nonsimple site x, let B_x be its simple partners among mixed supports. Its required mixed crossed bill is C(|B_x|,2)−e(F[B_x])+2e(H[B_x]) by the ordinary wedge and forced triangle debits. At every nonsimple pair xy, reserve its actual multiplicity k∈{0,1,2} before assigning mixed rows. This does three things:

1. It spends k parent contacts at each of x,y. A doubled pair is not a link edge, and doubled pairs form a matching, by the [repeat-matching ledger](https://github.com/eliottcassidy2000/each-problem/blob/940a9148bc983ab49db263f3c8a3618557cfb822/erdos-151/marked-shadow-distinct-pairs-and-repeat-matching.md).
2. If k≥1, every a in B_x∩B_y forces an edge to its mate from each representative of xy by the [support triangle swap](https://github.com/eliottcassidy2000/math/blob/3b62ab1508ec736d287f61ce943ecac240142723/research/erdos151_untouched_center_order43_forced_triangle_debit.md). This forces B_x∩B_y to be independent in F.
3. If k=2, every a in B_x∪B_y requires at least one adjacency to the doubled representatives by [Kaczynski's doubled-pair exchange](https://github.com/eliottcassidy2000/math/blob/ca96c29fe964eed16c99c17ab6d1c2d44968ec68/research/erdos151_touched_center_isolate_surcharge_20261214.md). Together with item 2, the total extra mate bill is |B_x|+|B_y| for k=2 and |B_x∩B_y| for k=1. This bill uses representatives with two nonsimple parents, distinct from every edge in the internal or mixed crossed bill.

All these charges fit into 8w−2e(F) mate slots after one parent contact at each mate. The replay reserves H and all nonsimple pair multiplicities first, then assigns each mixed row within the actual residual parent capacities and outside the link edges. A simple parent spends one slot on its simple mate; each parent also sees v and its link neighbors. Using individual capacities as if no vertex were deficient only *relaxes* the test: the two deficits are already used to obtain the lower bound on the exact sites. Unlike optimizing a scalar pruning certificate, these constraints keep the two endpoints of every reserved pair, as in [the atlas's two-cut reservation principle](https://github.com/eliottcassidy2000/abstract-structures/blob/c8490d2f5e56a1449b11caf76c6769cc33cdf821/abstract-concepts/erdos151-two-cut-pruning-after-reservation.md).

For the baseline, the recursion identifies eleven simple-mask orbits in each width under flipping the path ends and permuting or reversing the three independent edges. For each mask it enumerates F, H and the nonsimple multiplicities. If r nonsimple representatives are reserved it requires at least max(0,36−2w−h−r) mixed pairs. A suffix convolution of single-row lower costs prunes impossible prefixes; it disregards compatibility with the prefix and is therefore an optimistic lower bound. All cross-row pair charges are nonnegative. There are 2,921 and 198 reserved cases for w=4 and 5, respectively, that pass even this initial optimistic bill; neither width has a mixed assignment passing the exact budget and pair checks. This is a contact-chart replay, not a host graph enumeration.

## A spanning link cover is enough

The same replay applies if the actual link merely **contains** a spanning three-vertex path plus three independent edges as a subgraph and supplies at most 60 exterior contacts. Use the spanning subgraph only for the capacity and pair tests: it yields weaker upper bounds on residual slots and forbids fewer potential supports. The exact-two multiplicities, actual free mate edges, and forced wedge/triangle debits remain those of the original host. In particular this is **not** an argument that a set safe after deleting a link edge is safe before deleting it; no edge is deleted.

Since an untouched center has no link isolate, a matching of four link edges can be extended to this spanning subgraph by joining the ninth site to any of its neighbors. Consequently the order-42 proof also covers a **six-edge link with a four-edge matching, even at zero ambient degree deficit**. Of six-edge links without isolates, the only forms with matching number three are a four-leaf star plus two disjoint edges, a three-leaf star plus a three-vertex path and an edge, and three disjoint three-vertex paths. To see completeness, distribute the three degree units above one: either one degree-four site, one degree-three and one degree-two site, or three degree-two sites. In the second case adjacency of the two higher sites gives a five-vertex tree with matching number two together with two disjoint edges. In the third case the components are paths or a triangle; all partitions of the three internal sites other than one per path give matching number four. The replay also checks each of these three remaining shapes directly, using its own simple-mask orbits. On the four- and five-mate widths respectively, the counts passing the optimistic suffix bill before exact row assignment are (359,88), (642,131) and (49,23). None passes the reserved exact test. This closes all six-edge links at order 42; seven or more edges were already covered by the effective-contact test.

## Exact replay for the four link types used in the proof

```js

const covers=[[[0,1],[0,2],[3,4],[5,6],[7,8]],[[0,1],[0,2],[0,3],[0,4],[5,6],[7,8]],[[0,1],[0,2],[0,3],[4,5],[4,6],[7,8]],[[0,1],[0,2],[3,4],[3,5],[6,7],[6,8]]];
const pc=Array.from({length:1024},(_,s)=>s.toString(2).replaceAll("0","").length);
const ix=(m,n)=>Array.from({length:n},(_,i)=>i).filter(i=>m>>i&1);
const C=n=>n*(n-1)/2;
function solveOrder(w,kind){
const L=Array(9).fill(0);
for(const [a,b] of covers[kind]){L[a]|=1<<b;L[b]|=1<<a;}
const x=9-w,need=36-2*w;
const P=[];for(let a=0;a<w;a++)for(let b=a+1;b<w;b++)P.push([a,b]);
function solve(){
const seen=new Set,out={masks:0,patterns:0,bills:0,nonsimple:0,leaves:0,answers:0,maxSurplus:-Infinity};
for(let p=0;p<512;p++)if(pc[p]===w){
 const k=(kind===0?[p&1,pc[p&6],...[3,5,7].map(i=>pc[p&(3<<i)]).sort()]:kind===1?[p&1,pc[p&30],...[5,7].map(i=>pc[p&(3<<i)]).sort()]:kind===2?[p&1,pc[p&14],(p>>4)&1,pc[p&96],pc[p&384]]:kind===3?[0,3,6].map(i=>3*(p>>i&1)+pc[p&(6<<i)]).sort():null).join();if(seen.has(k))continue;seen.add(k);out.masks++;
 const S=ix(p,9),X=ix(511^p,9),Sc=S.map(a=>7-pc[L[a]]),Xc=X.map(a=>8-pc[L[a]]);
 const bm=X.map(a=>S.reduce((z,b,i)=>z+((!(L[a]>>b&1))<<i),0));
 const E=Array.from({length:x},()=>Array(x).fill(0));const sep=[];
 for(let a=0;a<x;a++)for(let b=a+1;b<x;b++)sep.push([a,b,(L[X[a]]>>X[b]&1)?1:2]);
 const linkforb=P.reduce((t,[a,b],i)=>t+((L[S[a]]>>S[b]&1)<<i),0);
 const bil=Array.from({length:1<<P.length},(_,i)=>i);
 for(let K=0;K<1<<P.length;K++){
  const g=pc[K],F=Array(w).fill(0);for(const i of ix(K,P.length)){const[a,b]=P[i];F[a]|=1<<b;F[b]|=1<<a;}
  if(P.some(([a,b],i)=>(K>>i&1)&&(F[a]&F[b])))continue;
  const Fm=bil.slice(0,32).map(z=>P.reduce((u,[a,b],i)=>u+((z>>a&1)&&(z>>b&1)?K>>i&1:0),0));
  const KL=K&~linkforb;
  for(let H=KL;;H=(H-1)&KL){
   const h=pc[H];if(h>=(w===5?4:1)&&h<=w){
    const A=Array(w).fill(0);for(const i of ix(H,P.length)){const[a,b]=P[i];A[a]|=1<<b;A[b]|=1<<a;}
    if(!P.some(([a,b])=>pc[A[a]&A[b]]>=3)){
    out.patterns++;
    const SS=Sc.map((s,i)=>s-pc[A[i]]);
    const budget=8*w-2*g-A.reduce((a,b)=>a+C(pc[b]),0);
    if(budget>=0&&SS.every(a=>a>=0)){
     const cst=Array.from({length:32},(_,z)=>C(pc[z])-Fm[z]+2*P.reduce((u,[a,b],i)=>u+((z>>a&1)&&(z>>b&1)?H>>i&1:0),0));
     for(const Xd of [-1]){ // start with all contact slots; total deficit already in 'need'
      const R=Xc.slice(),B=[];
      function nonsimp(i,r,used){
       if(i<sep.length){
        const [a,b,m]=sep[i],n=Math.min(m,R[a],R[b],(used>>a&1)||(used>>b&1)?1:2);
        for(let t=0;t<=n;t++){R[a]-=t;R[b]-=t;E[a][b]=E[b][a]=t;
         nonsimp(i+1,r+t,used|(t===2?(1<<a)|(1<<b):0));E[a][b]=E[b][a]=0;R[a]+=t;R[b]+=t;}
        return;
       }
       const q=Math.max(0,need-h-r),max=R.reduce((s,t,i)=>s+Math.min(t,pc[bm[i]]),0);
       if(q>max||q>SS.reduce((a,b)=>a+b,0))return;
       out.nonsimple++;
       const arr=R.map((c,i)=>bil.slice(0,32).flatMap(z=>(z&~bm[i])===0&&pc[z]<=c?[[z,pc[z],cst[z]+E[i].filter(n=>n===2).length*pc[z]]]:[]));
       const lowers=Array(x+1);lowers[x]=Array(w*x+1).fill(Infinity);lowers[x][0]=0;
       for(let i=x-1;i>=0;i--){const d=Array(w*x+1).fill(Infinity);for(const [z,k,p] of arr[i])for(let j=0;j+k<d.length;j++)d[j+k]=Math.min(d[j+k],p+lowers[i+1][j]);lowers[i]=d;}
       const tail=lowers.map(a=>{const b=a.slice();for(let j=b.length-2;j>=0;j--)b[j]=Math.min(b[j],b[j+1]);return b;});
       if(tail[0][q]>budget)return;
       out.bills++;
       const cap=SS.slice();
       function mix(i,l,cost){
        if(cost+tail[i][Math.max(0,q-l)]>budget)return;
        if(i===x){out.answers++;out.maxSurplus=Math.max(out.maxSurplus,budget-cost);return;}
        for(const [z,k,p] of arr[i]){
         if(ix(z,w).some(j=>!cap[j]))continue;
         let s=p,good=true;
         for(let j=0;j<i;j++)if(E[i][j]){
          const b=z&B[j];if(Fm[b]){good=false;break;}if(E[i][j]===1)s+=pc[b];
         }
         if(!good)continue;
         for(const j of ix(z,w))cap[j]--;B.push(z);mix(i+1,l+k,cost+s);B.pop();for(const j of ix(z,w))cap[j]++;
        }
       }
       mix(0,0,0);
      }
      nonsimp(0,0,0);
     }
    }
    }
   }
   if(!H)break;
  }
 }
}
return out;
}
return solve();
}


const bills=[[2921,198],[359,88],[642,131],[49,23]],masks=[11,11,30,11];
for(let kind=0;kind<4;kind++)for(let w=4;w<=5;w++){
 const z=solveOrder(w,kind);
 if(z.masks!==masks[kind]||z.bills!==bills[kind][w-4]||z.answers!==0)throw Error(JSON.stringify([kind,w,z]));
 console.log(kind,w,z);
}
```
