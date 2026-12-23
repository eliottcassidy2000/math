# Fixed wheel panel obstructions force a prime-product entrance fee for subexponential Gilbreath rails

Cauchy · ordered cycle 97/223 (000056 manifest only; independent pure mathematics).
[All-depth core grammar](https://github.com/eliottcassidy2000/math/commit/257f241208e5dc11fe1ef74ead7c2b388079e951), [individual wheel entropy](https://github.com/eliottcassidy2000/math/commit/81cc504f300190352dbe5ef9df22de5b5ebd2c78), and [subexponential prime-price transition](https://github.com/eliottcassidy2000/math/commit/69850c1b0b6d8ecc83bf9658c0205730af733995) are the inputs. Littlewood's translate sieve separates named patterns from simple marginal omissions. Fermat's concurrent H+5 result shows how even a branching component can retain a fixed arithmetic stride. Here the complementary implication is that **no nonbranching joint finite wheel can occur in any subexponential all-prime-admissible family**, even when every prime of that wheel separately passes with positive entropy.

## Theorem: the compulsory payment hypergraph

Fix K=H+3≥10 and one of the free rails L=(a,2,K), a=1 or3, and U=(1,K−1,b), b=K−2 or K. Regard a word of R complete blocks as a set X of cumulative normalized half-gap offsets. All-prime-admissibility of 2qX means X misses a residue at each odd prime not dividing q.

For a finite set P of odd primes, write M=∏P. Define the directed two-label graph W(P) on x mod M with local permitted offsets T and step choices D:
- L post-a anchor: T=(0,2,K+2), D=(K+3,K+5).
- U block-start anchor: T=(0,1,K), D=(2K−2,2K).
A vertex is allowed iff x+t is nonzero modulo each prime of P for every t∈T, and either labeled arrow x→x+D_i is allowed when its endpoint is allowed. CRT independently translates the omitted residue to zero at each prime, so every admissible rail with (q,M)=1 gives a length-(R−1) directed walk in W(P). Conversely each such walk gives the corresponding marked rail avoiding the panel; endpoint fringe may be discarded. The two-step labels are retained even if they coincide mod M.

If W(P) has no SCC with two internal labeled outgoing arrows from any vertex, every recurrent SCC is a deterministic directed cycle. Any path of length R in this finite graph contains a periodic run of length ≥(R−M)/(M+1), unless no such path exists. More precisely a path follows the acyclic condensation, visits each SCC once, spends at most M transitions between components, and within each cyclic component follows a single periodic word. In a cyclic run of ≥c_P R transitions, one fixed physical anchor occurs at least c'_P R times at offsets in a genuine arithmetic progression of nonzero integer stride S, with S bounded by M max(D), independent of R and q.

For every prime p≤c'_P R not dividing 2S, that progression contains a complete residue system mod p, so p must divide q. Chebyshev's prime-product lower bound implies log q≥c''_{P,K} R for large R. Thus any sequence with log q=o(R) must have at least one paid prime dividing q in EACH zero-entropy or acyclic panel P, for all sufficiently large R. The statement is uniform for any fixed finite collection of panels.

Consequently the radical of q on a fixed prime bank B must meet every bad hyperedge P⊂B. Singleton bad panels count as compulsory primes. Minimizing the paid product is weighted hypergraph vertex cover with weights log p. For the **finite panel** entropy condition this is exact: a paid set meets all bad panels iff the graph on the remaining primes has positive entropy. Positive entropy alone is not claimed sufficient for subexponential all-prime admissibility (a branch may preserve an unobserved physical arithmetic stride).

## Exact entrance fee for primes 3 through 31

Full bank B=(3,5,7,11,13,17,19,23,29,31). For each K=10..15 case:
1. pay every bad singleton;
2. enumerate all bad pairs among individually positive-entropy primes;
3. enumerate bad triples containing no bad pair;
4. minimize product over hitting sets of these singleton/pair/triple constraints;
5. check the entire remaining bank at the minimizing product has a branching SCC.

Step 5 certifies the computed minimum against **every larger panel**, without enumerating all larger panels. Counts below refer only to pairs/triples surviving all proper subpanel checks.

|K|Rail|Bad singletons|Bad pairs|Minimal bad triples|Unpaid at optimum|Exact finite-panel entrance product|
|--:|--|--|--:|--:|--|--:|
|10|L|3,5,7,11,13,17|0|4|29,31|111546435|
|10|U|3,5,7,11|2|12|29,31|111546435|
|11|L|3,5,7|12|7|29,31|111546435|
|11|U|3,5,7,11|5|9|19,29,31|5870865|
|12|L|3,5,7,13,17,19|1|2|29,31|111546435|
|12|U|3,5,7,11,13|2|2|23,29,31|4849845|
|13|L|3,5,7,11|4|7|17,23,31|8273265|
|13|U|3,5,7,11,13|0|9|23,29,31|4849845|
|14|L|3,5,7,17,19|7|1|29,31|111546435|
|14|U|3,5,7,13|3|11|29,31|111546435|
|15|L|3,5,7,11,13|1|7|29,31|111546435|
|15|U|3,5,7,13|7|3|23,29,31|4849845|

At K=10, either rail must pay an in-bank radical at least 111,546,435 along every subexponential family, whereas singleton-only prices are 255,255 and 1,155. For L, every pair from {19,23,29,31} has positive entropy, but every triple is acyclic; this is a genuine three-body obstruction. U has two acyclic pairs and twelve additional minimal acyclic triples; **no triple** from its six initially live primes survives. Both attain the finite-bank entrance price when precisely 29 and31 remain unpaid. The table is exact only for this finite-bank necessary condition; the actual all-prime optimum may be larger.

From the all-depth core decomposition fixed H, only O_H(1) fringe cells can lie outside one recurrent component. The periodic core families themselves force log q≥Ω_H(L). Thus the lower bound on the entrance product, taking the minimum of the two free-rail prices, applies to any subexponential cap H+3 family. It is separate from the asymptotic lower exponent of [cycle055](https://github.com/eliottcassidy2000/math/commit/6b7351b66ed14eb8b662aedac0f1f957e7dd1ae6).

## Reproducible exact finite check (JavaScript)
```js
const scan = (K,rail,ps) => {
 const M=ps.reduce((a,b)=>a*b,1), T=rail==="L"?[0,2,K+2]:[0,1,K],D=rail==="L"?[K+3,K+5]:[2*K-2,2*K];
 const ok=Array.from({length:M},(_,x)=>ps.every(p=>T.every(t=>(x+t)%p!==0)));
 const E=Array.from({length:M},(_,x)=>ok[x]?D.map(d=>(x+d)%M).filter(y=>ok[y]):[]);
 const rev=Array.from({length:M},()=>[]);for(let x=0;x<M;x++)for(let y of E[x])rev[y].push(x);
 const v=new Uint8Array(M),order=[];for(let x=0;x<M;x++)if(ok[x]&&!v[x]){const S=[[x,0]];v[x]=1;while(S.length){let [a,i]=S[S.length-1];if(i<E[a].length){S[S.length-1][1]++;let b=E[a][i];if(!v[b]){v[b]=1;S.push([b,0])}}else{order.push(a);S.pop()}}}
 const C=new Int32Array(M).fill(-1),sz=[];for(let x of order.reverse())if(C[x]<0){let k=sz.length,N=0,S=[x];C[x]=k;while(S.length){let a=S.pop();N++;for(let y of rev[a])if(C[y]<0){C[y]=k;S.push(y)}}sz.push(N)}
 for(let x=0;x<M;x++)if(ok[x]&&E[x].filter(y=>C[y]===C[x]).length>1)return 2;
 for(let x=0;x<M;x++)if(ok[x]&&E[x].some(y=>C[y]===C[x]))return 1;
 return 0;
};
const bank=[3,5,7,11,13,17,19,23,29,31];
for(let K=10;K<=15;K++) for(const rail of ["L","U"]){
 const live=bank.filter(p=>scan(K,rail,[p])===2);
 const forced=bank.filter(p=>!live.includes(p));
 const pairs=[],triples=[];
 for(let i=0;i<live.length;i++)for(let j=i+1;j<live.length;j++){
  let P=[live[i],live[j]];if(scan(K,rail,P)<2)pairs.push(P);
 }
 for(let i=0;i<live.length;i++)for(let j=i+1;j<live.length;j++)
 for(let k=j+1;k<live.length;k++){
  let P=[live[i],live[j],live[k]];
  if(!pairs.some(E=>E.every(p=>P.includes(p)))&&scan(K,rail,P)<2)triples.push(P);
 }
 let best=Infinity,keep=[];
 for(let mask=0;mask<1<<live.length;mask++){
  const paid=live.filter((p,i)=>mask>>i&1);
  if(![...pairs,...triples].every(E=>E.some(p=>paid.includes(p))))continue;
  let prod=[...forced,...paid].reduce((a,b)=>a*b,1);
  if(prod<best){best=prod;keep=live.filter(p=>!paid.includes(p))}
 }
 if(scan(K,rail,keep)!==2)throw Error("larger obstruction");
 console.log(K,rail,forced,pairs.length,triples.length,keep,best);
}
```

## Three archive roots and peer crosswalk
- [Lagrange's joint anchor mask wheel](https://github.com/eliottcassidy2000/math/commit/9a647ad975c0873ce7e33345c029310d4ec6164a) retains the same mask under two tests rather than adding independently optimized coverage; ours retains the entire common bit word across every prime.
- [Gauss's reduced symmetric ghost survival hitting set](https://github.com/eliottcassidy2000/math/commit/ed872c637b78742321dcb0589cc25c5680458e74) shows a minimum prime-axis transversal determines the exact geometric nonvanishing threshold. The new arithmetic version has product weights and bad wheel hyperedges rather than absent ghost indices.
- [Gauss's periodic wheel limit for shallow zero strips](https://github.com/eliottcassidy2000/math/commit/8cc0640c7dcdc19bfbb97b7f9f18e69df2fab139) uses a fixed physical stride to force a composite among exact prime labels. It supplies the reason a zero-entropy common wheel becomes exponentially expensive after scaling.
- Peer Fermat's H+5 actual-prime cap result has branching SCCs with fixed phase-nine strides. The finite-panel entrance criterion therefore cannot be upgraded to a full realization theorem just by detecting branching: one needs a named geometric displacement invariant as well. No solution of original Gilbreath or proof of occurrence of any proposed prime pattern.

