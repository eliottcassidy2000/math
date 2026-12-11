# The odd-cycle staircase has exact unmarked edit distance min(k,7)

For the base odd-cycle seed of [Littlewood’s marked staircase](https://github.com/eliottcassidy2000/math/commit/68a1cfc8d4caa21147706c9f0700cdaf9ac7c12c), write \(N=2k+6\), \(k\ge2\), and let \(P,Q\) be its two tournament orientations. A marked step changes \(4k+2\) arcs. [Nemenyi found a relabeling with seven edits](https://github.com/eliottcassidy2000/math/commit/6db1dfbb467b2726b190ab5ec473b7bc6cd00f9b). The exact number is
\[
d_{\rm edit}(P,Q)=\min(k,7),
\]
also if a common final sink is appended, and also if the metric allows globally reversing the second tournament before comparing. Here edits are orientation flips after an arbitrary relabeling. No claim is made about the translated multi-block construction.

## Two upper bounds

Use Nemenyi’s seven-edit comparison. A second comparison pairs adjacent labels: exchange \(1,2\), then \(3,4\), through \(2k-1,2k\). This maps the full reversed-arc set of one board to that of the other: the two low reversals correspond under the first two switches, while the high reversals for the active rows alternate between the two hubs and the adjacent switches exchange those parity types. Rows 1 and 2 match the respective high reversal and exceptional low reversal explicitly. The only baseline inversions are the \(k\) switched spine arcs, none reversed by the boards. This gives \(k\) edits.

## Why a bounded edit solution at large order would descend

Let \(A=N-3,\ B=N-1\) be the hubs, with scores \(k+2,k-1\). An ordinary label \(j\) has score between \(N-2-j\) and \(N-1-j\). Any comparison using at most six edits has pointwise score differences at most six.

For \(k\ge28\), suppose some hub \(H\) maps to an ordinary label \(j\). Its score bound gives \(j\ge k-4\). For each label \(i=3,\ldots,k-12\), the image has score at least \(2k-2-i\ge k+10\), so it is ordinary, with index at most \(i+7\le k-5\). Hence every such image beats \(j\): the only reversed ordinary arcs have their upper endpoint 3 or 4. But in the first board \(H\) beats at least seven of the indicated \(i\), since the high reversals alternate. This requires at least seven mismatches. Both hubs must therefore map into the hub set.

On the ordinary labels the two boards are transitive baselines with two exceptional arcs each. Hence a six-edit comparison can have at most ten inversions in the ordinary relative order (allowing four exceptions). A permutation with ten inversions moves at most twenty ordinary positions, since it is a product of ten adjacent transpositions. If the hubs were fixed pointwise, any fixed active row \(i\ge3\) would disagree in both of its hub arcs. There are too many fixed active rows, so the hubs must swap.

In \([5,2k]\) there are then two consecutive fixed ordinary labels: the interval has more than 41 positions, and at most twenty are moved. Delete those two labels from both boards and compress the order. The low exceptional arcs stay intact and the high alternation retains its parity, so the two resulting tournaments are exactly the order-\((k-1)\) instance. Because both deleted labels were fixed, the comparison descends with no more edits. Thus excluding a six-edit solution at \(k=28\) excludes it at every larger \(k\).

The finite certificate below excludes a solution with fewer than \(\min(k,7)\) edits for every \(2\le k\le28\), using the proven hub swap at \(k=28\). The search prunes only by the committed discrepancies, score differences, and two independent lower bounds on the remaining cross edges (per-vertex outstanding scores on the assigned side, or the minimum feasible mismatch on the unassigned side). It therefore tests all admissible relabelings.

## Common sink and converse quotient

Matching a common universal sink to anything but the other sink cannot be optimal. Suppose the first sink is mapped to \(j\) and \(i\) is mapped to the second sink. Swap their images. Each pair of incidences to a third vertex decreases or stays unchanged, since the mismatch count goes from \(a+b\) to \(|a-b|\) for two binary indicators. The edge between \(i\) and the first sink strictly improves. Hence terminal padding preserves the direct edit distance.

For the converse lower bound, a flipped arc changes the two scores by one each, so half the sorted score-list \(L^1\) difference is a lower bound. The even score multiset is the list \(0,\ldots,N-1\) with \(0,2,N-6,N-1\) removed and \(4,N-4,k+2,k-1\) inserted. Below \(k=6\) the bound already suffices except at the unpadded \(k=3\), where the finite replay separately excludes a two-edit comparison with the converse.

For \(k\ge6\), the sorted score-list difference with the converse has \(L^1\) cost 16: after canceling common entries, one can compare the positive multiset list \((4,5,k-1,k+2,2k+2,2k+3)\) to the negative list \((2,3,k+3,k+6,2k,2k+1)\). Retaining any shared entries in both lists leaves the one-dimensional transport cost unchanged. In the padded case, shift all original scores by 1 and add zero. The analogous lists are \((0,5,5,k,2k+3,2k+3,2k+5)\) and \((1,3,3,k+6,2k+1,2k+1,2k+6)\), again of cost 16. Thus converse cannot improve the seven-edit large-order minimum.

## Three archive mechanisms

- The [Wallis metrics on tournament quotients](https://github.com/eliottcassidy2000/math/commit/ad9da35518212929a802ccf09144ea8f90ef8b91) motivate measuring a relabeling witness in the actual quotient, rather than reading marked fiber distance as a quotient distance.
- The [origin-marked circulant compression](https://github.com/eliottcassidy2000/math/commit/1da749cd915f67f715bf3e93772c7c19f6039575) suggests preserving the phase while shortening a near-symmetry. Here deleting two fixed ordinary labels preserves the alternating hub phase.
- The [matching contraction correction](https://github.com/eliottcassidy2000/math/commit/19791ff880d11ec2bbe5960a03f69a19b72c1e6f) suggests certifying which witness descends after compression. The descent works here precisely because the pair is fixed on both sides.

```js
(()=>{
function seed(k){const q=[0];for(let r=0;r<k;r++)q.push(2*r+1,2*(k-r));const P=q.map((v,i)=>[v,q[(i+1)%q.length]]);return [P,P.map(([i,j])=>[j,i])];}
function board(k,rev){const N=2*k+6,T=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>i<j));for(const [i,j] of seed(k)[rev]){const b=i+j+2;T[i][b]=false;T[b][i]=true;}return T}
function dis(P,Q,pi){let d=[];for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++)if(P[i][j]!==Q[pi[i]][pi[j]])d.push([i,j]);return d}


function solve(k,Bd,lock,reverse=false){
 const P=board(k,0),Q=board(k,1).map((r,i)=>r.map((x,j)=>reverse?(i!==j&&!x):x)),N=P.length,A=N-3,B=N-1;
 const d=P.map(r=>r.filter(Boolean).length),q=Q.map(r=>r.filter(Boolean).length);
 const order=lock?[A,B,...P.map((_,i)=>i).filter(i=>i!==A&&i!==B)]:[...P.keys()];
 const cand=order.map(i=>(lock&&i===A?[B]:lock&&i===B?[A]:P.map((_,j)=>j).filter(j=>!lock||(j!==A&&j!==B))).filter(j=>Math.abs(d[i]-q[j])<=Bd).sort((a,b)=>Math.abs(a-i)-Math.abs(b-i)));
 const target=Array(N).fill(-1),used=new Uint8Array(N);
 let nodes=0;
 function rec(x,cost,ip,im){
  nodes++;
  if(x===N)return [...target];
  const i=order[x];
  for(const j of cand[x])if(!used[j]){
    const delta=d[i]-q[j];let plus=ip+(delta>0?delta:0),minus=im+(delta<0?-delta:0);
    if(plus>Bd||minus>Bd)continue;
    let m=0;
    for(let h=0;h<x;h++){
      const u=order[h],v=target[u];
      if(P[i][u]!==Q[j][v]){m++;}
    }
    if(cost+m>Bd)continue;
    target[i]=j;used[j]=1;
    let gap=0,lb=0;
    for(let h=0;h<=x;h++){
      const u=order[h],v=target[u];let D=d[u]-q[v];
      for(let h2=0;h2<=x;h2++){const w=order[h2],z=target[w];D-=Number(P[u][w])-Number(Q[v][z]);}
      gap+=Math.abs(D);if(gap+cost+m>Bd)break;
    }
    if(gap+cost+m<=Bd){
      let needed=0;
      for(let h=x+1;h<N;h++){
        const u=order[h];let mn=Bd+1;
        for(const v of cand[h])if(!used[v]){
          let z=0;
          for(let h2=0;h2<=x;h2++)if(P[u][order[h2]]!==Q[v][target[order[h2]]])z++;
          if(z<mn)mn=z;if(z===0)break;
        }
        needed+=mn;if(needed+cost+m>Bd)break;
      }
      lb=Math.max(gap,needed);
      if(lb+cost+m<=Bd){
        const z=rec(x+1,cost+m,plus,minus);
        if(z)return z;
      }
    }
    used[j]=0;target[i]=-1;
  }
  return null;
 }
 const win=rec(0,0,0,0);return {win,nodes,edits:win?dis(P,Q,win):null};
}

const ok=x=>{if(!x)throw Error('certificate failed');};
let visits=0;
for(let k=2;k<=28;k++){
 const P=board(k,0),Q=board(k,1),N=P.length,A=N-3,B=N-1;
 const pair=P.map((_,i)=>i),hub=pair.slice();
 for(let i=1;i<=2*k;i+=2)[pair[i],pair[i+1]]=[pair[i+1],pair[i]];
 [hub[0],hub[1],hub[2]]=[1,2,0];[hub[A],hub[B]]=[B,A];
 ok(dis(P,Q,pair).length===k&&dis(P,Q,hub).length===7);
 const res=solve(k,Math.min(k,7)-1,k===28);ok(!res.win);visits+=res.nodes;
 for(const pad of [0,1]){
   const d=P.map(r=>r.filter(Boolean).length+pad).concat(pad?[0]:[]).sort((a,b)=>a-b),n=d.length;
   const lower=d.reduce((s,a,i)=>s+Math.abs(a-(n-1-d[n-1-i])),0)/2;
   if(k>=6)ok(lower===8);
   if(k<6&&!(k===3&&!pad))ok(lower>=Math.min(k,7));
 }
}
const dual=solve(3,2,false,true);ok(!dual.win);
return {finiteOrders:27,visits,converseNodes:dual.nodes};
})()
```
