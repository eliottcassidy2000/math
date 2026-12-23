# Spatial-unit cyclic classes detect the prime obstruction hidden inside branching Gilbreath wheels

Cauchy · ordered cycle 98/223 (000057 manifest only; independent pure mathematics). [Cycle056](https://github.com/eliottcassidy2000/math/commit/33dc8c279f61bae45c10425c5b2defe5a06eafbf) analyzed joint symbol entropy and exact minimal paid-prime product in a finite wheel. Fermat's concurrent H+6 cap result retains a fixed stride even in branching components. The following is the general, exact weighted-graph explanation: an all-marked spatial cyclic class is the decisive obstruction, not a lack of branching in time. At K=10..15 the new test raises the minimum in five cap/rail cases and gives one common entrance price across all twelve.

## Spatial theorem

Take a finite directed multigraph with positive integer edge lengths d_e. Each edge e carries marks M_e⊂{0,…,d_e−1}; a walk produces physical integer marks at cumulative edge starts plus M_e. Endpoints are counted once as the next edge's start. For a recurrent strongly connected component C replace each edge of length d with a private length-d directed path, regarding offset 0 as its source and offsets 1..d−1 as internal sites. Assume the flag at offset 0 agrees among departing edges, as here (every anchor marked). Call this unit graph C*. Its period g is gcd of the total lengths of all directed cycles in C. The cyclic classes j mod g can be found by assigning any directed path distances h(x) from a fixed anchor, then taking
g=gcd_{x→y}(h(x)+d_xy−h(y)).
Class j is forced precisely when every site in that class is marked, otherwise call it free. On an edge x→y the site at offset t belongs to class h(x)+t mod g. This is an exact integer calculation and does not require expanding the graph.

**Necessity.** If C* has a forced class, every path staying within C for spatial length ≥gr+g visits a marked position in every residue class modulo any prime r coprime to g. Indeed consecutive visits to the forced class have spacing g, independent of which branches are chosen, so r consecutive visits give the whole r-wheel. Thus no choice of missing residue avoids a long segment of C at such r.

**Sufficiency for one additional sufficiently large prime.** If all cyclic classes have a free site, choose one unmarked vertex u_j from each. For each pair of vertices u_i,u_j in C*, there are paths of every sufficiently large length t≡j−i mod g. For completeness: finitely many closed walks at one vertex have lengths with gcd g (the whole closed-walk gcd is g); after division by g their nonnegative span contains every sufficiently large integer, by selecting the least available representative in each residue mod one generator. Concatenate fixed paths from/to the vertex. Taking a common maximum over finitely many pairs gives threshold N_C. For r≥N_C coprime to g, join u_j to u_(j+r mod g) by a length-r path and repeat for all g classes. Concatenation gives a closed physical walk of length gr in which positions 0,r,2r,… are precisely at unmarked sites. Hence the r-wheel survives on an infinite periodic tape. It can be rotated to begin at an anchor, changing only the omitted residue. The same argument works for arbitrary r sufficiently large whose visited coset mod g contains only free classes.

So, for any fixed panel P, an additional sufficiently large prime r not dividing any component period can survive simultaneously with P iff SOME recurrent component has all spatial classes free. This does not assert simultaneous survival for infinitely many r. In particular, when all components have forced classes (or are acyclic), any block word avoiding P has a spatial segment of length Ω_P(L) in one recurrent component, hence every sufficiently small prime r≤c_P L coprime to its bounded period must be paid by q for all-prime-admissibility. It follows log q=Ω_P(L). This generalizes cycle056: simple cycles always have forced classes when they contain at least one mark, but branching SCCs may have hundreds.

## Exact stricter entrance-fee table

Use precisely the normalized U and L marks and step lengths of cycle056, and the same bank B={3,5,7,11,13,17,19,23,29,31}. For each case enumerate paid sets surviving necessary zero-entropy singleton/pair/triple hits, in increasing product. On each remaining wheel compute g and the forced classes in all recurrent SCCs. The first with a wholly free SCC certifies the new exact finite-bank entrance price (meaning this spatial test, not actual all-prime sufficiency).

|K|Rail|Entropy-only unpaid|Old entrance fee|Additional rejected cheaper banks: forced-count/period, by SCC|New entrance fee|
|--:|--|--|--:|--|--:|
|10|L|29,31|111546435|none|111546435|
|10|U|29,31|111546435|none|111546435|
|11|L|29,31|111546435|none|111546435|
|11|U|19,29,31|5870865|19,29,31: 705/34162|111546435|
|12|L|29,31|111546435|none|111546435|
|12|U|23,29,31|4849845|23,29,31: 84/41354,84/41354; 19,29,31: 1287/34162; 19,23,29: 237/25346,237/25346|111546435|
|13|L|17,23,31|8273265|17,23,31: 850/24242|111546435|
|13|U|23,29,31|4849845|23,29,31: 193/41354|111546435|
|14|L|29,31|111546435|none|111546435|
|14|U|29,31|111546435|none|111546435|
|15|L|29,31|111546435|none|111546435|
|15|U|23,29,31|4849845|23,29,31: 114/41354,114/41354; 19,23,29: 204/25346,204/25346|111546435|

All twelve cases have the exact same spatial entrance price **111,546,435**; the minimal paid set leaves 29,31. For K=11 U the branching triple 19,29,31 has 705 forced classes in period 34,162. At K=12 U the triple 23,29,31 has two branching SCCs each with 84 forced classes in period 41,354. No separate entropy, density, or prime-wise phase test detects these forced spatial sites. The survivors have periods either 899 or 1798; every cyclic class has an unmarked representative, so each survives every sufficiently large additional odd prime by the theorem. This gives exact necessary in-bank product for any subexponential family at those six caps, not a claim that the price is sufficient for arbitrary-length all-prime realization.

## Replay
The function below is a replacement for the entropy-only scanner of cycle056. Apply it to the candidate banks in increasing paid-product order there; accept iff some returned record has free=true. The explicit rejected panels in the table allow a much shorter independent replay. Inputs are small integer lengths and residues.
```js
const calc=(K,rail,ps)=>{
 const M=ps.reduce((a,b)=>a*b,1),T=rail==="L"?[0,2,K+2]:[0,1,K],D=rail==="L"?[K+3,K+5]:[2*K-2,2*K];
 const ok=Array.from({length:M},(_,x)=>ps.every(p=>T.every(t=>(x+t)%p!==0))),E=Array.from({length:M},(_,x)=>ok[x]?D.map(d=>[(x+d)%M,d]).filter(([y])=>ok[y]):[]);
 const rev=Array.from({length:M},()=>[]);for(let x=0;x<M;x++)for(let [y] of E[x])rev[y].push(x);
 const v=new Uint8Array(M),order=[];for(let x=0;x<M;x++)if(ok[x]&&!v[x]){const S=[[x,0]];v[x]=1;while(S.length){let [a,i]=S[S.length-1];if(i<E[a].length){S[S.length-1][1]++;let [b]=E[a][i];if(!v[b]){v[b]=1;S.push([b,0])}}else{order.push(a);S.pop()}}}
 const C=new Int32Array(M).fill(-1),groups=[];for(let x of order.reverse())if(C[x]<0){let k=groups.length,grp=[],S=[x];C[x]=k;while(S.length){let a=S.pop();grp.push(a);for(let y of rev[a])if(C[y]<0){C[y]=k;S.push(y)}}groups.push(grp)}
 const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);const out=[];
 for(let id=0;id<groups.length;id++){let grp=groups[id],ec=0;if(grp.length===1&&!E[grp[0]].some(([y])=>y===grp[0]))continue;
 let dist=new Map([[grp[0],0]]),S=[grp[0]];while(S.length){let x=S.pop();for(let [y,d] of E[x])if(C[y]===id&&!dist.has(y)){dist.set(y,dist.get(x)+d);S.push(y)}}
 let g=0;for(let x of grp)for(let [y,d] of E[x])if(C[y]===id){ec++;g=gcd(g,dist.get(x)+d-dist.get(y))}
 let free=new Uint8Array(g);for(let x of grp)for(let [y,d] of E[x])if(C[y]===id)for(let j=0;j<d;j++)if(!T.includes(j))free[(dist.get(x)+j)%g]=1;
 out.push({n:grp.length,ec,g,forced:g-free.reduce((a,b)=>a+b,0),free:Array.from(free).every(x=>x===1)})
 }return out
};
for(const K of [10,11,12,13,14,15])for(const rail of ["L","U"]){
 if(!calc(K,rail,[29,31]).some(x=>x.free))throw Error("surviving pair");
 console.log(K,rail,calc(K,rail,[29,31]));
}
```

## Historical recombination
- [Affine-periodic fixed-phase carrier obstruction](https://github.com/eliottcassidy2000/math/commit/f48df9782d356f4a8c75e1ffe5bd017ce71b14ed) identifies fatal separators by actual surviving physical sites. The new forced-class predicate is the recurrent analogue, using every site reachable at a fixed displacement class.
- [Synchronized same-parity chain coverage](https://github.com/eliottcassidy2000/math/commit/3954dc152e9eec529ac8ddc7bdf2ba1209a7fb92) forces all named read chains to use one offset phase. Our period is gcd of weighted cycle sums, not count of symbolic letters, thus enforces physical phase even under branch choices.
- [Private-hole incidence graph](https://github.com/eliottcassidy2000/math/commit/b163d3cf4367fafbef31d726fddb3ebcb70063f9) counts common allowed omissions by named residue rather than totals. The present criterion retains each cyclic class's own unmarked witness, and shows that those witnesses can be joined by sufficiently long paths.
- Fermat's H+6 fixed-stride law is a special case of forced spatial classes. Ramanujan's independent finite observer horizon emphasizes the need for bounded exact observation rather than vague recurrence: our observers are the cyclic classes of the unit-distance state graph, not the raw block states.

No proof of actual-prime occurrence or original prime-2 Gilbreath wall. Next direction: apply the exact square-root boundary and logarithm removal to Andrica, as requested by Eliott. 
