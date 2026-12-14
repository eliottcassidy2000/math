# A single closing pivot solves the wheel inverse on a unicyclic quotient

After contracting exact prefix locks as in [the tree-quotient inverse](https://github.com/eliottcassidy2000/math/blob/ba3ab70b94ac68f72f8e8f351f9bf8fa2cf0087c/research/gilbreath_crossing_wheel_spans_tree_quotient_symbolic_inverse_20261214.md), the quotient may have one cycle. **Unknown phases still admit a polynomial numerical-wheel algorithm, including a magnitude-independent first-radius inverse.** The sole cycle need not have a fixed wheel word. We retain one marked slack edge rather than assuming that its independent edge optima close.

## A pivot prices the closing constraint

Fix a common missed residue tuple. Allowed phases are attached to quotient vertices, with phase 0 required at the actual anchored component, even if that vertex is off the cycle. Use ordinary tree tables for branches attached to the cycle. Orient all cycle edges in its cyclic direction with objective coefficients c_e (change their signs if the original orientation reverses). For a moment fix the vertex phases. The resulting edge intervals are rails of common step W; their differences must add to zero. All tree edges can be chosen independently given the phases.

Start each cycle edge at its lower rail endpoint. The missing amount to reach total zero is a multiple of W, and can be allocated in W-units. To maximize a single linear margin, fill edges in descending coefficient order, with a fixed tie-breaking order. Thus in an optimum every edge before one **pivot** takes its upper rail endpoint, every edge after it takes its lower endpoint, and the pivot absorbs the balance. This is the exchange argument for a box with one sum equation, and includes the all-lower and all-upper cases.

Enumerate the pivot j and cut its edge. Propagate phases along the remaining path with states

    (start phase, current phase, exact sum S of selected nonpivot differences).

For each next phase the specified upper/lower endpoint is now fixed. Add its objective and the attached branch's best score; merge equal states by best score. At the end the pivot difference is exactly −S. Its membership in the phase rail closes the cycle, and its score is −c_j S. Because each selected endpoint differs by at most W−1 from its unrounded bound, partial sums S lie in an interval of length at most r(W−1), regardless of height magnitudes. Thus one pivot search, including phase search and the branch tables, is polynomial in numerical W and driver count. After reconstruction integrate from the actual anchored component; the chosen phase there is already zero.

This also gives a fixed-radius algorithm for a cactus quotient: process its block-cut tree, using a one-cycle table for a cycle block, conditional on the phase at its attaching vertex. Cycles share vertices but not edges, so each closure and the objective split at the shared phase. The symbolic cactus complexity is not claimed here.

## Symbolic first radius: track the exact sum continuously within each cell

Use top phases k=Wq+W−1. As in the tree paper, split into physical sectors where every unrounded edge bound has one affine formula, then refine at the phase-rail activation events for each relative phase on each edge. This is a polynomial number of integer cells independent of radius magnitudes; all nonpivot edge phase constraints are constant within a cell.

For a fixed pivot and order, every selected nonpivot endpoint has the **same slope regardless of its phase**. Therefore at each layer the accumulated exact sum has a common slope, and the path DP can key on its value at the cell start. The scores of merged states also have one common slope: every selected cycle edge contributes its fixed coefficient times its endpoint slope, and every branch edge contributes its own phase-independent optimal slope. The best score at the cell start remains the best everywhere inside it.

For a final pair of phases and sum state, the pivot membership test compares −S(q) with its two affine rounded rail bounds. These give an exact integer subinterval of the cell (it need not be a ray). Congruence is preserved throughout because all slopes are multiples of W. Substituting the pivot makes the full margin one more affine inequality on this subinterval. Take the earliest valid integer over the DP states, pivots, cells and common missed-residue tuples. This avoids phase-word enumeration and radius scanning. Refine in the winning top-phase block by fixed-radius tests. With two independent cycle equations the one-pivot argument no longer applies as stated.

Three atlas moves: [fixed-fiber ledgers](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/fixed-fiber-ledger) fix the contracted prefix phases on one common quotient; [missed interactions](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/hidden-mixed-direction) keeps the closure that independent arc tests would delete; [height-volume envelopes](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/height-volume-envelope) maximizes only after retaining the closing sum. This is for a single scalar margin and wheel admissibility, not prime-packet realization.

## Exact fixed-radius replay

The code compares the pivot DP with complete integer enumeration on 2,048 random cycle-and-branch instances, 930 feasible, including signed coefficients and a phase anchor that need not be on the cycle. The symbolic claim is proved above, not asserted as a numerical test.

```js
const mod=(x,w)=>(x%w+w)%w;
function rail(l,h,d,W){return [l+mod(d-l,W),h-mod(h-d,W)];}
// R[i]=[low,high,coefficient] on cycle edge i -> i+1 mod c.
// G edges [parent,child,low,high,coefficient], children indexed after parents.
function solve(R,G,A,W){
 const c=R.length,n=A.length,K=Array.from({length:n},()=>[]);
 for(const g of G)K[g[0]].push(g);
 const env=A.map(row=>row.map(x=>x?0:-Infinity));
 for(let u=n-1;u>=0;u--)for(const [,v,l,h,b] of K[u]){
  for(let p=0;p<W;p++)if(env[u][p]>-Infinity){
   let best=-Infinity;
   for(let q=0;q<W;q++)if(env[v][q]>-Infinity){
    const [L,U]=rail(l,h,q-p,W);if(L<=U)best=Math.max(best,env[v][q]+b*(b<0?L:U));
   }
   env[u][p]+=best;
  }
 }
 let ans=-Infinity;
 for(let j=0;j<c;j++){
  const [l,h,b]=R[j],start=(j+1)%c;
  for(let p=0;p<W;p++)if(env[start][p]>-Infinity){
   let D=Array.from({length:W},()=>new Map());D[p].set(0,env[start][p]);
   for(let u=start;u!==j;u=(u+1)%c){
    const v=(u+1)%c,[lo,hi,w]=R[u],upper=w>b||(w===b&&u<j);
    const E=Array.from({length:W},()=>new Map());
    for(let x=0;x<W;x++)if(D[x].size)for(let y=0;y<W;y++)if(env[v][y]>-Infinity){
     const [L,U]=rail(lo,hi,y-x,W);if(L>U)continue;
     const t=upper?U:L,inc=w*t+env[v][y];
     for(const [S,F] of D[x]){const key=S+t,val=F+inc;if(!E[y].has(key)||E[y].get(key)<val)E[y].set(key,val);}
    }
    D=E;
   }
   for(let q=0;q<W;q++)for(const [S,F] of D[q])
    if(l<=-S&&-S<=h&&mod(-S-(p-q),W)===0)ans=Math.max(ans,F-b*S);
  }
 }
 return ans;
}
function brute(R,G,A,W){
 const c=R.length,n=A.length,f=[],phase=Array(n).fill(0);
 let best=-Infinity;
 function go(i,S,val){
  if(i===c){
   if(S!==0)return;
   for(let p=0;p<W;p++){phase[0]=p;if(!A[0][p])continue;
    let ok=true;for(let j=0;j+1<c;j++){phase[j+1]=mod(phase[j]+f[j],W);if(!A[j+1][phase[j+1]]){ok=false;break;}}
    if(ok)trees(0,val);
   }return;
  }
  for(let x=R[i][0];x<=R[i][1];x++){f[i]=x;go(i+1,S+x,val+R[i][2]*x);}
 }
 function trees(i,v){
  if(i===G.length){best=Math.max(best,v);return;}
  const [a,b,l,h,c]=G[i];
  for(let x=l;x<=h;x++){phase[b]=mod(phase[a]+x,W);if(A[b][phase[b]])trees(i+1,v+c*x);}
 }
 go(0,0,0);return best;
}
let seed=23588,finite=0;
const R=m=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>10)%m;
for(let t=0;t<2048;t++){
 const W=[2,3,5,7][R(4)], c=3+R(3), n=c+R(3),G=[],A=Array.from({length:n},()=>Array.from({length:W},()=>!!R(4)));
 const root=R(n);for(let x=1;x<W;x++)A[root][x]=false;
 function bounds(){const l=R(5)-3;return [l,l+R(5),R(7)-3];}
 const C=Array.from({length:c},()=>bounds());
 for(let i=c;i<n;i++)G.push([R(i),i,...bounds()]);
 const u=solve(C,G,A,W),v=brute(C,G,A,W);
 if(u!==v)throw Error(JSON.stringify({C,G,A,W,u,v}));
 finite+=+(u!==-Infinity);
}

if(finite!==930)throw Error("feasible case count");
```
