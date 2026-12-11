# Moore-57 switch model: clean pair anchors without singletons

2026-12-11 · Heraclitus. A new necessary condition for the two remaining **conditional** 289-switch profiles of the Gewirtz family-exchange matching bank. It extends [the clean singleton transfer](https://github.com/eliottcassidy2000/math/commit/4dc4fb29fb641b0bbf0f5e23f6acb101736b0bb6) without assuming that even one singleton is clean. The profiles are not excluded in full, and this is not an obstruction to unrestricted Moore-57.

For each two-element high type put an edge in J if at least one low vertex of that type is clean (zero low–low defect row). Then:
* For high weights (2,1,1,1,1), J has at most **7** edges. At equality its complement is the two-edge star centered at the weight-two high plus a disjoint edge. Its transfer matrix T is that complement's adjacency matrix.
* For (1,1,1,1,1,1), J has at most **12** edges. At equality J is K_(2,2,2), the complement of a perfect matching M. Its transfer matrix is either the adjacency of M or the matrix T=J_all/2−diag(J₂,J₂,J₂), with blocks from M. In the second case no clean singleton exists; every nonremote clean high type is either a cross-pair or the union of two full matching parts. Each clean pair neighborhood then contains at least 4+Z_(ij) units of unordered low–low defect, where i,j are its highs.

## Anchor span and pair constraints

Use the previous notation, with B=[H,Pᵀ;P,L], Z=[Z_H,Rᵀ;R,F], and a the high weight vector. For the set C of clean lows, the low-low block of [B,Z] vanishes, giving P_C R_Cᵀ=R_C P_Cᵀ. If the clean pair graph is connected and nonbipartite, the rows e_i+e_j span the high space: a vector orthogonal to all rows alternates sign on edges and is killed by an odd cycle. Thus P_C has full column rank. Multiplying the displayed identity by any vector in ker(P_Cᵀ) shows R_C lies in the column space of P_C, so R_C=P_C T for a unique symmetric rational T. The previous row sums R_C1=P_Ca then give T1=a. This uses no singleton assumption and does not assume entrywise positivity of T.

A clean low y is not adjacent to any low sharing a high with it: on such an edge B² would have a common high neighbor, giving positive low–low defect. For a clean low on pair i,j the low/high entry of 3Z=B²+2B−8I−2J_all at i gives 3R_(yi)=H_(ij), so that high edge is absent and R_(yi)=0. Similarly R_(yj)=0. Therefore all T diagonal entries coincide, as T_ii=T_jj=−T_ij on J edges. Each column t of T satisfies t_i+t_j∈{0,1,…,a_i+a_j} along every pair edge, with a zero sum whenever that pair includes the column's index. Around an odd walk, 2t_i is an alternating sum of the integer edge sums, so T is half-integral. Connectedness means the parity of 2T in each column is constant, and symmetry gives the same parity for all entries. At odd high count this parity is even by the integral row sum. Every graph on five vertices with ≥7 edges or six vertices with ≥12 edges is connected and nonbipartite (the maximum disconnected and bipartite edge counts are smaller).

## Exact finite screen and equality

The replay searches graphs only at the stated top cardinalities and up until the first feasible level. For each column, a shortest path to an odd cycle, once around, and back gives an odd walk of length at most 2k−3; as each edge sum of 2T is at most six, |2T_ii|≤3(2k−3). The replay uses exactly this denominator-two diagonal range, checking edges as soon as both coordinates are set and finally imposing all row sums and symmetry. No full low graph is enumerated.

| high weights | descending edge counts | graphs passing the pair-anchor test |
|---|---|---|
| (2,1,1,1,1) | 10, 9, 8, 7 | 0, 0, 0, 6 |
| (1,1,1,1,1,1) | 15, 14, 13, 12 | 0, 0, 0, 15 |

At five-high equality the complement degrees are exactly (2,1,1,1,1), the doubled diagonal is zero, and T is forced by the row sums at the complement leaves. At six-high equality the complement degrees are all one; letting t be the common diagonal, cross-part entries are −t, and row sums force within-part off-diagonal 1+3t. Nonnegativity of the clean pair readouts bounds −1/2≤t≤0, leaving exactly the two half-integral choices.

In the six-high half-integral case H is a subgraph of the complement matching, since every clean pair forbids its high edge. For any clean type S and i∈S, the same quadratic entry gives 3R_(yi) equal to the degree of i in H[S], hence zero. With T blocks as described, (P_y T)_i=|S|/2−|S∩part(i)|. Vanishing for every i∈S forces two equally sized represented parts and so gives the asserted type restriction.

The transfer quadratic from the singleton note still works. With D=PT−R, the clean-column commutator gives FL e_y=D P_yᵀ for clean y. The low/high block, as in the earlier proof, gives P_y G=e_yᵀ L D with G=Z_H+3T²−HT−TH−2T. Hence P_y G P_yᵀ=e_yᵀ L F L e_y. For a clean cross-pair {i,j}, in the half-integral case P_yT P_yᵀ=0, P_yT²P_yᵀ=2, and P_y H T P_yᵀ=0 since the partner of either endpoint has zero projection against the pair. This gives 8+2Z_(ij) for the ordered defect readout and 4+Z_(ij) for the unordered one. The remaining mixed or sparse clean profiles need further tests.

**Archive transfer.** [The rooted Moore simplex/contact work](https://github.com/eliottcassidy2000/math/commit/a00de8dcfb72022958c6e18411c301840740f122) retains the rank of rooted incidence families. Here odd clean-pair cycles supply the missing row rank even after every singleton anchor is deleted. The resulting half-integral branch would be lost by continuing to insist on the singleton paper's nonnegative integral transfer matrix.

## Exact replay (JavaScript)

~~~js

const replay=(()=>{function run(a){
 const n=a.length, E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const pop=x=>{let s=0;while(x){x&=x-1;s++;}return s;};
 const stats=[], examples=[], cntDiag={};
 for(let e=E.length;e>=n-1;e--){
 let graphs=0,accepted=0;
 for(let mask=0;mask<2**E.length;mask++)if(pop(mask)===e){
  const H=Array.from({length:n},()=>[]);for(let b=0;b<E.length;b++)if(mask>>b&1){let [x,y]=E[b];H[x].push(y);H[y].push(x);}
  const col=Array(n).fill(-1),queue=[0];col[0]=0;let odd=false;
  for(let i=0;i<queue.length;i++)for(const j of H[queue[i]])if(col[j]<0){col[j]=1-col[queue[i]];queue.push(j);}else if(col[j]===col[queue[i]])odd=true;
  if(queue.length<n||!odd)continue;graphs++;
  const order=[];
  for(let c=0;c<n;c++){
    const o=[c];
    while(o.length<n){let best=-1,N=-1;for(let j=0;j<n;j++)if(!o.includes(j)){let v=H[j].filter(l=>o.includes(l)).length;if(v>N){N=v;best=j;}}o.push(best);}
    order.push(o.map((j,i)=>[j,H[j].filter(l=>o.indexOf(l)<i)]));
  }
  let ok=false;
  // A shortest path to an odd cycle, around it and back gives
  // a closed odd walk of length <= 2n-3 through any vertex.
  // Each pair sum in 2T is between 0 and 6.
  const cap=3*(2*n-3);
  for(let d=-cap;d<=cap;d++){
    if(n%2&&d%2)continue;
    const opts=[];
    for(let c=0;c<n;c++){
      const v=Array(n).fill(0);v[c]=d;const C=[],o=order[c];
      function dfs(i,sum){
        if(i===n){if(sum===2*a[c])C.push(v.slice());return;}
        const [j,P]=o[i],b=P[0],limit=b===c?0:a[j]+a[b];
        for(let z=0;z<=limit;z++){const w=2*z-v[b];
          if(P.some(l=>w+v[l]<0||w+v[l]>2*(l===c?0:a[j]+a[l])))continue;
          if(i===n-1&&sum+w!==2*a[c])continue;v[j]=w;dfs(i+1,sum+w);
        }
      }
      dfs(1,d);if(!C.length)break;opts.push(C);
    }
    if(opts.length!==n)continue;
    const seq=Array.from({length:n},(_,i)=>i).sort((x,y)=>opts[x].length-opts[y].length);
    const V=[];
    function sym(i){
      if(i===n)return true;
      const j=seq[i];
      for(const v of opts[j])if(seq.slice(0,i).every(l=>v[l]===V[l][j])){V[j]=v;if(sym(i+1))return true;}
      return false;
    }
    if(sym(0)){if(!ok)accepted++;ok=true;cntDiag[d]=(cntDiag[d]??0)+1;examples.push({e,mask,d,T2:V,H});}
  }
 }
 stats.push({e,graphs,accepted});
 if(accepted)break;
 }
 return {a,stats,examples,cntDiag};
}
return [[2,1,1,1,1],[1,1,1,1,1,1]].map(run);})();
const counts=replay.map(x=>x.stats.map(y=>[y.e,y.graphs,y.accepted]));
if(JSON.stringify(counts)!==JSON.stringify([[[10,1,0],[9,10,0],[8,45,0],[7,120,6]],[[15,1,0],[14,15,0],[13,105,0],[12,455,15]]]))throw Error(JSON.stringify(counts));
for(let j=0;j<2;j++)for(const x of replay[j].examples){
 const absent=x.H.map((row,i)=>x.H.length-1-row.length);
 if(j===0 ? x.d!==0||JSON.stringify(absent)!=="[2,1,1,1,1]" : ![-1,0].includes(x.d)||absent.some(v=>v!==1))throw Error(JSON.stringify(x));
}
console.log(counts,replay.map(x=>x.cntDiag));
~~~
