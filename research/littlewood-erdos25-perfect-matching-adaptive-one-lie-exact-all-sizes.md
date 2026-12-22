# Exact adaptive once-only one-lie budget for the perfect-matching carrier

Extends [Nemenyi's matching alias query budgets](https://github.com/eliottcassidy2000/math/blob/df8791999c612b5698edb6d613c5a48f53f982c9/research/nemenyi-erdos25-perfect-matching-alias-exact-named-pair-query-budgets.md). **Theorem:** on 2m labeled vertices, m≥2, identifying the unknown perfect matching with one possible adversarial wrong binary edge membership report, no physical edge reread, has exact worst-case adaptive cost

    m²+m−1 = m(m−1)+(2m−1).

Thus n=4,6,8,10 give 5,11,19,29. This is the synthetic named-pair observer, not an arithmetic escape example.

## Lower bound: the no-first adversary tracks a one-defect matching graph

Maintain G comprising all edges not yet answered no. Keep as candidates exactly the perfect matchings that use at most one edge outside G. Answer no if this set remains nonempty after deleting the queried edge. Otherwise answer yes. Such a yes is forced for every currently surviving candidate, because all have already used one deleted edge and contain the queried edge. This answer adds no new candidate constraint. The set only shrinks, so past positive answers remain true for all candidates. Hence the adversary is legal with at most one lie along the entire transcript, and at termination G admits exactly one matching M with at most one edge missing.

If no edge of M is missing, then between any two matched edges all four cross edges must be missing: each cross edge retained in G would produce an alternative matching with at most one missing edge by switching the two pairs (use the opposite cross edge even if it is missing). Thus G=M and the negative-query count is at least binom(2m,2)−m=2m(m−1).

If exactly one edge f of M is missing, between f and ANY other matched edge all four cross edges must be missing. Otherwise switch those two pairs, removing the missing f; the alternative needs at most one missing cross edge. Between two retained M edges, at most two cross edges can remain, since any three would permit two disjoint retained cross edges, yielding an alternative still with just the missing f. Therefore
    e(G)≤m−1+2 binom(m−1,2)=(m−1)².
The number of negative queries alone is at least binom(2m,2)−(m−1)²=m²+m−1. For m≥3 the first case gives an even larger lower bound. This argument allows arbitrary adaptive edge order and requires no reread.

For m=2 each first edge is in exactly one of three matchings. The adversary answers no, leaving two clean candidates and one spent-lie candidate. If only three reads remain, the adaptive sphere bound would require 2·(3+1)+1≤2³, false. This derives the same lower bound 5 at m=2.

## Upper bound: once the first unmatched vertex appears, the lie is spent

Maintain a list of available vertices. Until an unmatched vertex occurs, take a pivot a and query all its available partners in any fixed order, stopping at the first positive reply and removing that pair. If every reply is negative, set a aside as unmatched. A truthful matching cannot have such an unmatched pivot; therefore the single lie has already occurred, either a false negative or an earlier false positive. If all vertices are paired positively, the matching is correct: any distinct perfect matching would omit at least two of those positives, demanding two lies.

After the first unmatched pivot, all future reads are truthful. Continue searching the odd remaining set for its one unmatched vertex; when the second unmatched vertex is found, the remaining even graph has a true perfect matching. Use the ordinary clean strategy there, inferring the final possible partner without a physical read. The two unmatched vertices u,v and the m−1 recorded pairs are now known.

All pairs recorded after the first unmatched pivot are truthful. If the lie was a false negative, the correct repair is to pair u,v. If it was an earlier false positive on (a,b), precisely one of two replacements (a,u)(b,v) or (a,v)(b,u) is correct, all other pairs being true. These are the only possibilities. A replacement is possible only if BOTH proposed cross edges are still unqueried: any earlier negative on them would require a second lie. For each surviving proposed alternative, query its pivot edge (a,u) or (a,v), stopping on yes. These queries are fresh, truthful (the lie is spent) and distinguish that alternative from every other one. If none wins, use u,v.

## Pricing the repair

Let 2k be the number of vertices when the first unmatched pivot occurs. Earlier paired searches cost at most m²−k², minus the number of skipped partner queries at those stages. The first unmatched costs 2k−1. The subsequent odd search has one unmatched vertex and takes at most k(k−1) queries: induction on odd cardinality 2k−1, either the first pivot is unmatched and the even clean remainder costs (k−1)(k−2), or it has a partner and the smaller odd problem has that same bound. In either case the first pivot costs at most 2k−2.

Each possible repair alternative uses the pivot of its earlier recorded pair and one of u,v. That cross edge was available but skipped in that earlier search (both unmatched vertices are removed only at or after the first unmatched stage). Two different alternatives charge distinct skipped queries. Thus the repair cost is at most the savings in the earlier search. Total ≤m²−k²+(2k−1)+k(k−1)=m²+k−1≤m²+m−1. If no unmatched ever appears, total ≤m². The strategy never rereads an edge.

With one flagged erasure in addition to one lie, erasing the first query and running the same lower-bound adversary yields at least m²+m queries (m≥3; n=4 likewise by the residual sphere argument). Exact finite minimax at n=4,6 gives 6,12 respectively; a matching general upper with erasure is not asserted.

## Exact independent replay

Exhausted all 21,240,3045 combinations of perfect matching and one lie location or none respectively at n=4,6,8. The strategy attains worst cases 5,11,19.

```js
function test(n){let E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 let idx=new Map(E.map(([i,j],k)=>[i*n+j,k])),id=(a,b)=>idx.get(Math.min(a,b)*n+Math.max(a,b));
 function go(V){if(!V.length)return [0];let a=V[0],out=[];for(let j=1;j<V.length;j++){
  let b=V[j],m=1<<id(a,b);for(let s of go(V.filter((_,i)=>i!==0&&i!==j)))out.push(m|s)}return out}
 let M=go(Array.from({length:n},(_,i)=>i)),max=0,sc=0;
 for(let truth of M)for(let lie=-1;lie<E.length;lie++){let seen=new Map,r=Array.from({length:n},(_,i)=>i),pairs=[],prior=[],un=[];
 let read=(a,b)=>{let e=id(a,b);if(seen.has(e))throw Error("reread");let x=(truth>>e&1)^+(e===lie);seen.set(e,x);return x};
 while(r.length){let a=r.shift(),j=-1;for(let i=0;i<r.length;i++){if(un.length===2&&i===r.length-1){j=i;break;}if(read(a,r[i])){j=i;break;}}
 if(j>=0){let b=r.splice(j,1)[0];pairs.push([a,b]);if(!un.length)prior.push([a,b]);}else un.push(a);}
 let result=pairs.reduce((s,[a,b])=>s|(1<<id(a,b)),0);
 if(un.length){if(un.length!==2)throw Error("unpaired");let [u,v]=un,base=result|(1<<id(u,v)),done=false;
 for(let [a,b] of prior){for(let [c,d] of [[u,v],[v,u]]){let e=id(a,c),f=id(b,d);
 if(seen.has(e)||seen.has(f))continue;if(read(a,c)){result=(result^(1<<id(a,b)))|(1<<e)|(1<<f);done=true;break;}}if(done)break;}if(!done)result=base;}
 if(result!==truth)throw Error("decode");max=Math.max(max,seen.size);sc++;}
 if(max!==n*n/4+n/2-1)throw Error("budget");return {n,max,sc}}
for(let n of [4,6,8])test(n);
```

The erasure values use separate exact minimax, tracking the zero-lie and spent-lie state masks A,B and unread edges; a binary branch shifts the mismatching A candidates into B, while a flagged erasure removes the address without changing either mask. At a state with d further queries and r remaining erasures, the sphere prune is |A|(1+d−r)+|B|>2^(d−r). At n=6, depth11 with one erasure rejects, depth12 accepts, with 1,309,139 memo states across upper and lower replays.

## Three archive transfers

- [December rank-one Tate cut code sphere bound](https://github.com/eliottcassidy2000/math/blob/98b4a50200d47444a6130bbb5a75ce82ea116aae/research/tate_cut_code_one_lie_exact_adaptive_all_ranks_20261214.md) separates one unspent-lie special candidate from already spent alternatives. Here the first unmatched vertex certifies exactly that resource transition.
- [Euler's Gilbreath many-tetrahedron lie correction](https://github.com/eliottcassidy2000/math/blob/98b4a50200d47444a6130bbb5a75ce82ea116aae/research/euler-gilbreath-adaptive-one-lie-many-tetrahedra.md) detects a local inconsistent block and then uses fresh matching edges. Here the two unmatched endpoints select the terminal repair rather than an arbitrary known block.
- [Tournament switching adaptive triangle reads](https://github.com/eliottcassidy2000/math/blob/98b4a50200d47444a6130bbb5a75ce82ea116aae/research/tournament-switching-adaptive-triangle-one-lie-and-erasures.md) explicitly keeps the once-only physical address constraint and distinguishes a faulty report from a changed underlying structure.

In the Hardy/Nemenyi temporal matching alias model this proves the exact unrestricted-size adaptive repair budget for named pair reports, not a result about prime distribution or full #25.
