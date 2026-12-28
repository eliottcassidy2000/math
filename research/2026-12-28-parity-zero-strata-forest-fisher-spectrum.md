# Exact parity-law zero strata, series cuts, and Fisher spectrum for forest zeros

This advances the user's XOR score observer discussion. The March [tournaments/even graphs archive](https://github.com/eliottcassidy2000/math/blob/484e61c81f70e3a2a9fbfed08d68f6807c394ff5/07-reflections/tournaments-and-even-graphs.md) motivates retaining signed cycle data, but the quotient by the cycle kernel does NOT require a direct sum of cut and cycle spaces over F2, which can fail. Compare the [named sparse-height saturation layers](https://github.com/eliottcassidy2000/each-problem/commit/03fea117bec89020edb151ca08279ec84d6b3479): here the ranks are real Fisher ranks, not integral Smith indices.

## 1. Entire global law, including exact zeros

On a labeled complete graph K_n let independent edge signs have means t_e∈[-1,1]. Observe only vertex outdegree parities, with the fixed orientation offset removed. Fourier coefficient for cut U modulo complement is C_U=∏_(e∈δU)t_e. Let Z be the graph of zero means, with k connected components. C_U≠0 iff U is a union of Z-components. Therefore the *entire partition* of zero-components is recoverable: vertices are equivalent iff no nonzero Fourier character separates them. Neither individual zero edges inside a component nor nonzero means inside that component are identifiable from the law alone.

For each pair of distinct components i,j define T_ij=product of all cross-edge means (necessarily nonzero). Quotient cut products are those of the complete k-vertex model T. Their magnitudes follow from star and two-component products, T_ij²=C_i C_j/C_{ij}. Star signs determine the quotient sign vector modulo the even-degree cycle code. For k=2 use the empty cut product1 and the single nontrivial cut; k=1 has no quotient parameters. Thus two mean vectors have the same law iff they have the same labeled zero-component partition, all the same magnitudes |T_ij|, and all the same quotient star signs. This is a global exact classification rather than local nonsingularity.

As a finite example, for t_e∈{-c,0,c}, fixed 0<c<=1, each partition into k blocks gives exactly 2^(k-1) parity laws: intercomponent magnitudes c^(|i||j|) are fixed by block sizes, and any star sign vector with product+1 is realizable. Total laws = Σ_k S(n,k)2^(k-1) (half the Touchard polynomial at2), i.e. 11,47,227 for n=3,4,5. For a fixed law with block sizes s_i, fiber multiplicity is 2^(E_cross-k+1) ∏_i Σ_{connected simple G on s_i} 2^(binom(s_i,2)-|E(G)|), since each inside block must have connected zero graph and arbitrary remaining edge signs. This represents loss of names and continuous parameters separately.

## 2. Fisher rank and singular tiers

Assume all means in (-1,1). The parity law is fully supported; on its parity hyperplane the density denominator is bounded above and below along a fixed approach to any interior zero stratum. By Parseval the Fisher matrix is uniformly comparable as a quadratic form to the Gram of the Fourier derivative rows. At exact zeros these split by the count of zero edges crossing a cut: zero-free cuts give binom(k,2) independent intercomponent bundle directions, and a cut crossing exactly one zero edge exists iff that edge is a bridge of Z. Different bridges give disjoint Fourier supports. Thus rank=binom(k,2)+b, b=#bridges. This matches the independent rank theorem in the discussion.

Approach the stratum by t_e=c_e ε on zero edges and t_e=c_e on nonzero edges, fixed c_e≠0 interior, ε↓0. Normalize parameter displacements by their fixed c_e. With x coordinates on nonzero edges and y on zero edges, a cut crossing r zero edges has derivative row (up to a fixed nonzero scalar)

ε^(r-1) Σ_{e∈δU∩Z}y_e + ε^r Σ_{e∈δU\Z}x_e.

For r=0 omit the first sum. Choose one reference cut U_e crossing just each bridge e. By a bounded near-identity change, y'_e=y_e+ε Σ_{δU_e\Z}x_e, these reference rows are the coordinate rows y'_e. Subtract ε^(r-1) times the appropriate reference rows from all other cut rows crossing bridges (bounded row operations with bounded inverses). The remaining r=1 rows are ε times differences of nonzero incidence rows; r=2 rows have order ε only in their *nonbridge zero coordinates*.

The zero-free span has dimension binom(k,2). Each bridge split L_e in its zero-component i, combined with a union of other components, differs from the reference split and zero-free cut by -2 times the indicator of edges from L_e to those components (cut identity for disjoint sets). For any pair of zero-components i,j the cross space at these levels consists of the constant function plus functions of individual bridge-block variables on either shore, of rank 1+b_i+b_j. The child-subtree indicators of the bridge tree are linearly independent modulo constants. Summing over component pairs shows precisely b(k-1) new nonzero-mean directions at order ε.

A cut crossing exactly two zero edges that are not bridges corresponds to a two-edge cut in a bridgeless block. Distinct nonbridge edges e,f form such a pair iff every zero-graph cycle contains either both or neither: equivalently e+f belongs to the binary cut space. Equality of cycle-space coordinate functionals is an equivalence relation, so these pairs form disjoint complete graphs (series classes), of sizes s>=2. No two-edge cut can use only one nonbridge and one bridge, since restriction to the bridgeless block would leave a one-edge cut. In zero coordinates each such cut supplies the leading row y_e+y_f (the fixed nonzero scalings were already absorbed). Pair-sum incidence over R has rank 1 at s=2, and s at s>=3. It is disjoint from the nonzero-mean bridge-split directions. Denote this sum of class ranks by R_series.

Consequently, for *every interior zero graph*, the physical-mean Fisher spectrum has exactly binom(k,2)+b eigenvalues of order Θ(1), exactly b(k-1)+R_series of order Θ(ε²), and all remaining O(ε⁴). Proof of the order claim: the bounded row/coordinate operations above isolate the spans by increasing exponent; project later rows onto the orthogonal complement of former spans. For any finite weighted row bank, min-max bounds imply eigenvalue Θ(ε^(2r)) for each increase in cumulative span at row order ε^r (choose an increasing-order basis for the lower bound, use the preceding span for the upper bound). No cancellations between distinct Fourier monomials can create missing levels.

## 3. Full spectrum when Z is a forest

Let b=n-k (all zero edges are bridges). In log-coordinate row weights (before the physical rescaling), let V_r be the span of all cut indicators crossing at most r zero edges. Then
dim V_0=binom(k,2), dim V_1=binom(k,2)+kb, dim V_2=M=binom(n,2).

The first two were established above (add b independent reference cuts distinguished by their zero coordinates). To prove V_2 full, root each zero tree and choose a wall set of at most two tree edges. Assign arbitrary signs to the roots and flip sign on crossing each marked wall. The corresponding cut vector on pair ij is (1-s_i s_j)/2. For two different components, average over all root signs multiplied by the character σ_iσ_j; this isolates the cross-component tensor of the two rooted sign vectors. With at most one wall on each of the two components, their sign vectors span each tree's full vertex-coordinate space (constant plus child-subtree indicators). Hence all cross-component edge vectors lie in V_2.

Average over root signs without a character and subtract the zero-wall baseline to isolate within-tree cut indicators. A single wall e gives the indicator of paths containing e. Two walls e,f give XOR of the two indicators, so their sum minus the two-wall vector, divided by2, gives the indicator of paths containing both. In a tree every path with at least two edges is specified by its extreme ordered edge pair, and paths containing those two contain the whole specified path. Indexed by paths in nondecreasing length, the single-edge and paired-extreme-edge indicator matrix is triangular with diagonal1, so spans all within-tree pair coordinates. Thus V_2=R^M.

Returning to physical coordinates by the bridge-reference elimination, the residual nonzero-coordinate span through order ε² has rank dim V_2−b=M−b. Therefore the **complete forest-zero spectrum** is
- Θ(1): binom(k,2)+b;
- Θ(ε²): b(k−1);
- Θ(ε⁴): M−binom(k,2)−kb.
In particular a spanning tree of vanishing means has n−1 eigenvalues Θ(1) and every other eigenvalue Θ(ε⁴), with no intermediate tier. All-zero complete graph is NOT a forest; there the familiar singleton/two-cut exponents are different. This result closes the finite geometric graph family, not a stochastic finite-sample recovery theorem.

## 4. Replays

Global law classification exact on all 27,729,59049 ternary-sign inputs at n=3,4,5; respectively 11,47,227 distinct laws. Forest cut-span checks cover every zero forest through n=5 and 300 further deterministic generated forests each at n=6,7,8. General first-two physical tiers verified on all zero patterns through n=5 plus deterministic generated examples at higher orders. Rank modulo a large prime gives an independent lower-rank certificate in these finite checks, while the real-valued proofs above give upper ranks and exact field interpretation.
```json
{"checks":{"lawChecks":[{"n":3,"checked":27,"lawCount":11},{"n":4,"checked":729,"lawCount":47},{"n":5,"checked":59049,"lawCount":227}],"forestChecks":[{"n":3,"ct":7,"byComponents":{"1":3,"2":3,"3":1}},{"n":4,"ct":38,"byComponents":{"1":16,"2":15,"3":6,"4":1}},{"n":5,"ct":291,"byComponents":{"1":125,"2":110,"3":45,"4":10,"5":1}},{"n":6,"ct":300,"byComponents":{"1":119,"2":98,"3":56,"4":20,"5":6,"6":1}},{"n":7,"ct":300,"byComponents":{"1":153,"2":86,"3":44,"4":12,"5":5}},{"n":8,"ct":300,"byComponents":{"1":188,"2":78,"3":23,"4":9,"5":2}}]},"tier":[{"n":3,"ct":8,"nontriv":1,"large":1},{"n":4,"ct":64,"nontriv":25,"large":19},{"n":5,"ct":1024,"nontriv":682,"large":407},{"n":6,"ct":300,"nontriv":300,"large":300},{"n":7,"ct":300,"nontriv":300,"large":150},{"n":8,"ct":300,"nontriv":0,"large":0}]}
```
```js
function checkParity(n,all=true){
 let E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);let M=E.length,C=[];for(let u=1;u<1<<(n-1);u++)C.push(E.map(([i,j])=>((u>>i)^(u>>j))&1));
 let laws=new Map,inv=new Map,checked=0;
 for(let k=0;k<3**M;k++){let z=k,t=E.map(()=>{let a=z%3;z=Math.floor(z/3);return a-1});let p=Array.from({length:n},(_,i)=>i);const rt=i=>p[i]===i?i:(p[i]=rt(p[i]));for(let e=0;e<M;e++)if(!t[e]){let [i,j]=E[e];p[rt(i)]=rt(j)}let c=p.map((_,i)=>rt(i)),roots=[...new Set(c)],c2=c.map(x=>roots.indexOf(x));let logmag=new Map,sign=Array(roots.length).fill(1);for(let e=0;e<M;e++){let [i,j]=E[e],a=c2[i],b=c2[j];if(a===b)continue;let key=[Math.min(a,b),Math.max(a,b)].join(",");logmag.set(key,(logmag.get(key)||0)+1);sign[a]*=t[e];sign[b]*=t[e]}
 let key=JSON.stringify([c2,[...logmag.entries()].sort(),sign]),law=C.map(row=>{let x=1,d=0;for(let e=0;e<M;e++)if(row[e]){x*=t[e];d++;if(x===0)break}return x===0?"0":`${x}/${d}`}).join(";");
 if(laws.has(law)&&laws.get(law)!==key)throw Error("same law diff invariant");if(inv.has(key)&&inv.get(key)!==law)throw Error("same invariant different law");laws.set(law,key);inv.set(key,law);checked++;
 }
 return {n,checked,lawCount:laws.size}
}
function rank(A,m){A=A.map(r=>r.slice());let s=0,P=1000003;let inv=a=>{let x=1,b=P-2;for(;b;b>>=1,a=a*a%P)if(b&1)x=x*a%P;return x};for(let j=0;j<m&&s<A.length;j++){let i=s;while(i<A.length&&!A[i][j])i++;if(i===A.length)continue;[A[s],A[i]]=[A[i],A[s]];let b=inv(A[s][j]);for(let h=s+1;h<A.length;h++){let c=A[h][j]*b%P;if(c)for(let k=j;k<m;k++)A[h][k]=(A[h][k]-c*A[s][k]%P+P)%P} s++}return s}
function checkForests(n,tries=1000){let E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);let M=E.length,C=[];for(let u=1;u<1<<(n-1);u++)C.push(E.map(([i,j])=>((u>>i)^(u>>j))&1));let state=124812912,ri=m=>{state=(Math.imul(state,1664525)+1013904223)>>>0;return state%m},out={},ct=0;for(let z=0;z<(M<=10?2**M:tries);z++){let p=Array.from({length:n},(_,i)=>i),rt=i=>i===p[i]?i:(p[i]=rt(p[i])),Z=Array(M).fill(0),b=0,valid=true;for(let e=0;e<M;e++){let [i,j]=E[e],a=rt(i),d=rt(j);if(M<=10?(z>>e&1):ri(3)===0){if(a===d){if(M<=10){valid=false;break}else continue;}Z[e]=1;p[a]=d;b++}}if(!valid)continue;let k=n-b,R=[[],[],[]];for(let row of C){let x=row.reduce((s,v,i)=>s+v*Z[i],0);for(let r=x;r<=2;r++)R[r].push(row)}let ranks=R.map(rows=>rank(rows,M)),ans=[k*(k-1)/2,k*(k-1)/2+k*b,M];if(ranks.some((r,i)=>r!==ans[i]))throw Error(`n=${n},b=${b}, ranks=${ranks},ans=${ans}`);out[k]=(out[k]||0)+1;ct++}return {n,ct,byComponents:out}}
function checkZeroTier(n,tries=300){
  let E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);let M=E.length,C=[];for(let u=1;u<1<<(n-1);u++)C.push(E.map(([i,j])=>((u>>i)^(u>>j))&1));let state=74812317,ri=m=>{state=(Math.imul(state,1664525)+1013904223)>>>0;return state%m},ct=0,nontriv=0,large=0;
 for(let z=0;z<(M<=10?2**M:tries);z++){let Z=Array.from({length:M},(_,i)=>M<=10?(z>>i&1):ri(2)),p=Array.from({length:n},(_,i)=>i),rt=i=>i===p[i]?i:(p[i]=rt(p[i]));for(let e=0;e<M;e++)if(Z[e]){let [i,j]=E[e];p[rt(i)]=rt(j)}let k=new Set(p.map((_,i)=>rt(i))).size;
 let R=C.map(v=>({v,ze:v.flatMap((x,i)=>x&&Z[i]?[i]:[])})),ref=new Map;for(let {v,ze} of R)if(ze.length===1&&!ref.has(ze[0]))ref.set(ze[0],v);let b=ref.size;
 let bases=R.filter(x=>x.ze.length===0).map(x=>x.v),one=R.filter(x=>x.ze.length===1).map(x=>x.v.map((v,i)=>v-ref.get(x.ze[0])[i]));
 let r0=rank(bases,M),r01=rank(bases.concat(one.map(row=>row.map(v=>v<0?1000002:v))),M);
 // Signed subtraction converted mod p.
 let two=R.filter(x=>x.ze.length===2&&x.ze.every(i=>!ref.has(i))).map(x=>x.v.map((v,i)=>v&&Z[i]?1:0));
 let distinct=new Map;for(let row of two){let ids=row.flatMap((x,i)=>x?[i]:[]);distinct.set(ids.join(","),ids)}
 let q=Array.from({length:M},(_,i)=>i),root=i=>q[i]===i?i:(q[i]=root(q[i]));for(let [i,j]of distinct.values())q[root(i)]=root(j);let comps=new Map;for(let [i,j]of distinct.values()){let a=root(i);if(!comps.has(a))comps.set(a,new Set);comps.get(a).add(i);comps.get(a).add(j)}let add=0;for(let S of comps.values()){let x=S.size;add+=x===2?1:x;if(x>=3)large++;for(let i of S)for(let j of S)if(i<j&&!distinct.has(`${i},${j}`))throw Error("series not complete")}
 if(r0!==k*(k-1)/2||r01-r0!==b*(k-1)||rank(two,M)!==add)throw Error(JSON.stringify({n,k,b,r0,r01,add,twoRank:rank(two,M)}));if(add)nontriv++;ct++
 }return {n,ct,nontriv,large}
}
console.log([3,4,5].map(n=>checkParity(n)));
console.log([3,4,5,6,7,8].map(n=>checkForests(n,300)));
console.log([3,4,5,6,7,8].map(n=>checkZeroTier(n,300)));
```

The marked group of zero-component bundles determines exact law, bridge and two-cut series classes determine first two physical Fisher scales, and a forest's two-wall cut spans determine all remaining scales. This connects the user's binary incidence/cycle dictionary to singular statistical geometry without identifying Fisher rank with bit entropy or proving a conjecture about Hamilton path counts.
