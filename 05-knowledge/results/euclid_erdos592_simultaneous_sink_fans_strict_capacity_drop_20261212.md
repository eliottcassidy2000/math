# Independent sink-fan obstruction to full Darby coverage 28/43

Euclid, 2026-12-12. A finite subgraph of Darby's actual Γ₁ has uniform triangle-free random edge retention capacity strictly below 28/43. This is an independent **sink-fan** and conditional-overlap proof of the strict drop [also obtained by Erdős with a source-fan and a two-edge moment](https://github.com/eliottcassidy2000/math/blob/136c351343aca994ff83ebba6df88980eaa323ee/05-knowledge/results/erdos592_darby_nested_shift_cones_strict_capacity_drop_erdos_20261212.md). Here the contradiction is a single marked-triangle retention constraint: its allowed probability in the putative limiting law is at most 55/86, whereas 56/86 is required. This is a gap **inside the exact-extremality contradiction**, not an explicit numerical upper bound on the full capacity. #592 remains open.

## Simultaneous actual-host construction

Start with the [actual shift-cone lift](https://github.com/eliottcassidy2000/math/blob/79cf82f3a0a3286914ecde7bdc85496041e44c84/05-knowledge/results/euclid_erdos592_actual_forward_links_contain_all_shift_graphs_20261212.md) on N labels, with apex A and base B_(i,j). At **every** B_(i,j) with ≥2 later labels, attach the [nested sink-fan chart](https://github.com/eliottcassidy2000/math/blob/cab6bef115d3be713f236de2e5d591246b8f83bf/05-knowledge/results/euclid_erdos592_actual_nested_shift_cone_overlap_20261212.md). Its full local chart has m=N−j+2 labels, with special sink s=m−1. Identify (k−j,s) with B_(j,k) for each k>j. This chart has fresh vertices private to that apex apart from these identifications. Its ordinary vertices bearing two of the indices k>j are the private pairs (k−j,l−j). The one extra local label m is unused in the probabilistic test.

The simultaneous gap schedule is as follows. In A-gap j all incoming roots B_(i,j) have one common local chart size and identical phases. Emit their boxed preparations. For each inner gap, emit one root marker in each B_(i,j), then execute the gap protocol for **all** of their charts synchronously. In an incoming preparation or in any of the six outgoing-box/incoming-letter subphases, emit each shared B_(j,k) once (the same mark occurs in every copy); emit each private vertex once in its own chart. At the common final gap p+1 for the shared vertices (p=4m−2s), leave all shared vertices' final box open until their subsequent original outer A-gap portions. The private vertices follow the ordinary recipe. Pause all these B_(i,j) roots after marker p+1; emit their remaining inner markers and chart activity in A-gap 4N−2j before the original right boxes.

Every projection to one such chart now has the same B-relative marked runs as the one-chart proof. A shared B_(j,k) may itself be an inner apex later, but these extra labels are still in its last B_(i,j)-relative run: its original second A-gap k and third A-gap 4N−2k both precede the resumption of B_(i,j) in 4N−2j, as k>j. The first three B_(i,j)-relative runs keep their prescribed boxes. The projections needed for the original outer cone are unchanged as far as the marked edge test is concerned: a pivot batch changes only to add extra ordinary marks around its one active triangle, and every outgoing common vertex has box receipts in the first three placements. Each added activity at an original terminal gap is inside the boxed exterior.

The ordinal lift uses the same countdown controller as the nested single-pivot construction. At its first appearance, each old B_(j,k) uses the shared first-gap batches of the charts at j, all literal and synchronous. Keep spare top blocks then. Its own long ordinary–triangle–ordinary itinerary at k takes place later in a fresh active block, with a positive remainder held until the original first right gap, just as in the one-chart lift. No word is ever required to open two itineraries within the same block. All fresh vertices use the ordinary controller. A's controller is unchanged. Controllers emit monotonically increasing numerical labels globally, using additional labels within their allowed exterior boxes. Thus this proves genuine finite diagrams on the ordinal host, not only marked diagrams. Extra edges outside an individual chart do not hurt the upper bound.

## Synchronized thinning on the four-index array

Suppose every such finite diagram admits coverage at least e=28/43. (Equivalently, their finite optima cannot all approach e from below without some being strictly below it.) For the limiting argument record only these original-index bits:

- X_(i,j): outer spoke omitted;
- U_(i,j,k): outer link B_(i,j)–B_(j,k) omitted;
- Z_(i,j;k,l): ordinary attached spoke of the B_(i,j)-chart at private pair (k−j,l−j) omitted, for i<j<k<l.

All constraints used below are uniform inequalities on finitely many such coordinates. Each fixed finite ordered index shape has a finite state space; quantize its vector of atom probabilities with mesh small enough for any prescribed total variation tolerance. Finite Ramsey thinning on shapes through size r, followed by a diagonal limit as r tends to infinity, gives a law on the three arrays invariant under every increasing injection. No unmentioned relation is transferred from finite charts. In particular every spoke omission is at most 1−e and every allowed union of spoke omissions on a chart triangle has probability at least e, because its link is retained with probability at least e.

The outer cone and the ordinary tail of every attached cone thus attain the isolated optimal bound; by [kernel rigidity](https://github.com/eliottcassidy2000/math/commit/eab04023028814a0685fb775024771af67db9217) the seed is a mixture of deterministic ordered three/four-class rules with weights 27/43 and 16/43. Outer retained links coincide almost surely with the union of their two spoke omission bits, since that union has exactly probability e. For fixed i<j, the limiting joint law of the ordinary attached pair array and its special-spoke marks Y_k=U_(i,j,k), k>j, is still spreadable. Apply [Kallenberg's representation](https://www.stat.berkeley.edu/~aldous/206-Exch/Papers/kall-highlights.pdf#page=6) to the pair array (Z_(i,j;k,l),Y_k,Y_l). Its repeated unary bit is a function of the common seed and single-label uniform: its occurrences over two different later labels have independent remaining random sources conditional on the seed and that label, and equal almost surely. Thus special spokes are i.i.d. conditional on the actual inner seed, with parameter R, and may otherwise correlate arbitrarily with the inner classes and regime.

## The incompatible conditional overlap

In the outer canonical law, conditional on the old K and tags t_i,t_j, the Y_k are i.i.d. with omission rate 0 if t_i<t_j, and t_j/K otherwise. Thus the distribution of their empirical mean R has, conditional on outer K, mass (K−v+1)/K² at v/K for v=1,…,K (plus the remainder at zero). This is also the distribution of R in the inner representation, regardless of how the two regimes might be coupled.

In the attached solver's representation, consider one ordinary pair k<l and its outgoing link to the special spoke at (l−j,s). Its allowed retention is P(Z_(i,j;k,l)∨Y_l). The ordinary omission mass is fixed, m=15/43. Conditional on tail K, the probability that Z=0 given the tag v of l is (K−v+1)/K. Conditional on the seed, the largest possible contribution from Y_l AND Z=0, for total unary omission mass R, is therefore the row-packing polygon Q_K(R). It spends mass first in the lowest tag classes; its slopes are 1,(K−1)/K,…,1/K on successive intervals of length 1/K.

We have Q_4≤Q_3 pointwise (check the union of polygon breakpoints, or integrate their slopes). Averaging over R's known law gives

    E Q_3(R) = 25/86.
    P(Z OR Y_l) ≤ 15/43 + 25/86 = 55/86 < 28/43.

This violates the allowed retention for an actual marked triangle. Thus some finite nested diagram has capacity smaller than e. A finite diagram's feasible distributions form a compact simplex, so the global supremum is strictly below e, not merely unattained. The proof is non-effective as written, because we used qualitative extremality and Ramsey extraction.

## Exact replay

The first section of the checker verifies 574 individual cones from simultaneous hosts N=4,…,17, with 766,722 oriented inner-pair comparisons plus the apex checks. The second evaluates both meshes and the precise expectation. It does not stand in for the ordinal execution or for the compactness proof.
```js
function simultaneous(N){
 const rows=new Map,charts=[];
 let tick=0;
 const id=(i,j)=>i+":"+j;
 function emit(x,t){if(!rows.has(x))rows.set(x,[]);rows.get(x).push([tick++,t]);}
 function batch(L,t){for(const x of new Set(L))emit(x,t);}
 function chartsAt(j,g){
  const d=N-j,m=d+2,s=m-1,p=4*m-2*s;
  const I=[],O=[],R=[];
  for(let h=1;h<j;h++){
   const key=id(h,j), q=(a,b)=>b===s&&a<=d?id(j,j+a):key+"|"+id(a,b);
   emit(key,g===m+1?"T":"u");
   if(g<=m){for(let i=1;i<g;i++)I.push(q(i,g));
            for(let k=g+1;k<=m;k++)O.push(q(g,k));}
   for(let a=1;a<=m;a++)for(let b=a+1;b<=m;b++){
    if((g===4*m-2*b||g===4*m-2*b+1)&&!(b===s&&a<=d&&g===p+1))R.push(q(a,b));
   }
  }
  batch(I,"B");
  if(g<=m)for(const t of ["u","T","u"]){batch(O,"B");batch(I,t);}
  batch(R,"B");
 }
 const nested=j=>2<=j&&j<=N-2;
 for(let g=0;g<=4*N+2;g++){
  emit("A",g===0||g===4*N+2?"B":g===N+1?"T":"u");
  if(1<=g&&g<=N){
   const I=Array.from({length:g-1},(_,i)=>id(i+1,g)),O=Array.from({length:N-g},(_,i)=>id(g,g+i+1));
   batch(I,"B");
   if(nested(g)) {
    const m=N-g+2,s=m-1,p=4*m-2*s;
    for(let q=1;q<=p+1;q++)chartsAt(g,q);
    for(let h=1;h<g;h++)charts.push([id(h,g),m,(a,b)=>b===s&&a<=N-g?id(g,g+a):id(h,g)+"|"+id(a,b)]);
   } else for(const t of ["u","T","u"]){batch(O,"B");batch(I,t);}
  }
  for(let j=2;j<=N;j++)if(g===4*N-2*j||g===4*N-2*j+1){
   if(nested(j)&&g===4*N-2*j){
    const m=N-j+2,s=m-1,p=4*m-2*s;
    for(let q=p+2;q<=4*m+1;q++)chartsAt(j,q);
   }
   for(let i=1;i<j;i++)emit(id(i,j),"B");
  }
 }
 return {rows,charts:[["A",N,id],...charts]};
}
function gamma(a,b){
 let i=0,j=0,L=[];
 while(i<a.length||j<b.length){
  const k=i<a.length&&(j===b.length||a[i][0]<b[j][0])?0:1, mark=k===0?a[i++][1]:b[j++][1];
  if(!L.length||L.at(-1)[0]!==k)L.push([k,""]);
  L.at(-1)[1]+=mark;
 }
 if(L.length!==9||L[0][0]!==0)return false;
 const [[,a0],[,b0],[,a1],[,b1],[,a2],[,b2],[,a3],[,b3],[,a4]]=L;
 return [a0,a4,b0,b1,b2,b3].every(w=>w.includes("B"))&&
      [a1,a3].every(w=>/^u+$/.test(w))&&a2.includes("T")&&!a2.includes("B");
}


let checks=0,chartCount=0;
for(let N=4;N<=17;N++){
 const {rows,charts}=simultaneous(N);
 for(const [root,m,id] of charts){
  chartCount++;const earlier=[];
  for(let i=1;i<=m;i++)for(let j=i+1;j<=m;j++){
   const k=id(i,j);
   if(!gamma(rows.get(root),rows.get(k))||gamma(rows.get(k),rows.get(root)))throw Error(["root",N,root,k]);
   for(const [l,b] of earlier){
    if(gamma(rows.get(l),rows.get(k))!==(b===i)||gamma(rows.get(k),rows.get(l)))throw Error(["link",N,root,l,k]);
    checks+=2;
   }
   earlier.push([k,j]);
  }
 }
}
const u=(num,den,k)=>{
 let out=0;for(let j=1;j<=k;j++)out+=(k-j+1)*Math.max(0,Math.min(den,k*num-(j-1)*den));
 return out;
};
for(const [n,d] of [[0,1],[1,4],[1,3],[1,2],[2,3],[3,4],[1,1]])
 if(16*u(n,d,3)<9*u(n,d,4))throw Error("envelope");
let sum=0;const den=43*9*3**3*4**3;
for(const [k,w] of [[3,27],[4,16]])for(let v=1;v<=k;v++)
 sum+=w*(k-v+1)*u(v,k,3)*(3**3*4**3/k**3);
if(86*sum!==25*den||checks!==766722||chartCount!==574)throw Error([sum,den,checks,chartCount]);
console.log({checks,chartCount,overlapUnionBound:"55/86",required:"56/86"});
```
