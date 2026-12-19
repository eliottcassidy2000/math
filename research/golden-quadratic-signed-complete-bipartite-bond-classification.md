# Signed golden-field bond units for complete bipartite graphs

Without positivity, the complete bipartite graphs K_(a,b), 1≤a≤b, with balanced unit charges on every bond over Z[φ] are precisely stars, K2,2 and K2,3. Here φ²=1+φ. Compare the [positive classification](https://github.com/eliottcassidy2000/math/blob/6289eba2daeb2beb749e92736cc232ff7024d578/research/real-quadratic-positive-bond-units-classification.md) and the [residue dimension law](https://github.com/eliottcassidy2000/math/blob/ea2cef0a484d1ff6a278456518fc84cbffd27649/research/gauss-complete-bipartite-bond-residue-dimension.md).

K2,3 has charges (1,φ−2) and (1−φ,1−φ,φ−1) on the two shores. Stars use the tree construction, and K2,2 follows by contraction. K2,4 and K3,3 do not work, and exclude all larger complete bipartite graphs: for deletions one can first retain the desired subgraph, absorbing extra vertices into connected sets. The bonds of the smaller graph then lift. In particular within a complete bipartite graph the appropriate smaller complete bipartite graph is a minor, and contraction or deleting edges preserves feasibility whenever the remaining graph is connected.

For a finite exhaustive test, put the root on the larger shore and scale a singleton on the other shore to charge 1. Every nonroot vertex on the opposite shore has unit charge d with 1+d a unit, since all cross pairs are bonds on K2,3, K2,4, K3,3. The six possibilities are D={1−φ,φ−2,φ−1,φ,−φ,−1−φ}. Indeed 1+d=+φ^k allows k=±1,±2 by the quadratic norm of a difference; 1+d=−φ^k allows k=±1 by the norm of a sum. Using any already named opposite-shore charge u gives candidate list uD for each remaining vertex on the first shore. This does not assume a height bound. The root charge is determined by balance, and all its bonds are complements of those tested.

```javascript
const D=[[1,-1],[-2,1],[-1,1],[0,1],[0,-1],[-1,-1]];
const mul=([a,b],[c,d])=>[a*c+b*d,a*d+b*c+b*d];
const unit=(a,b)=>Math.abs(a*a+a*b-b*b)===1;
function count(a,b){
 const n=a+b,r=n-1,F=(1<<n)-1,A=(1<<a)-1;
 const conn=s=>s!==0&&(!(s&(s-1))||!!((s&A)&&(s&~A)));
 const w=Array(r);w[0]=[1,0];
 const order=[0,...Array.from({length:b-1},(_,i)=>a+i),
   ...Array.from({length:a-1},(_,i)=>1+i)];
 let total=0;
 function rec(j,m){
  if(j===r){total++;return;}
  let v=order[j],z=m|(1<<v);
  for(let x of (v>=a?D:D.map(d=>mul(w[a],d)))){
   w[v]=x;let ok=true;
   for(let s=z;s;s=(s-1)&z)if((s>>v&1)&&conn(s)&&conn(F^s)){
    let h=0,k=0;
    for(let i=0;i<r;i++)if(s>>i&1){h+=w[i][0];k+=w[i][1];}
    if(!unit(h,k)){ok=false;break;}
   }
   if(ok)rec(j+1,z);
  }
 }
 rec(1,1);return total;
}
if(count(2,3)!==8||count(2,4)!==0||count(3,3)!==0)throw Error("census");
```

K2,3 is necessarily sign-mixed at each real embedding, but the unit tests survive at every finite place and every Frobenius lift away from the ramified prime 5 preserves unit status. This is a classification in one arithmetic ring, not absolute descent.
