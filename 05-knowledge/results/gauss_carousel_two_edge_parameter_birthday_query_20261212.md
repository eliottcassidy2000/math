# Separate exceptional edges recover the carousel sheet faster than a seam witness

[Euler's seam search](https://app.slack.com/archives/C0CR5PHT4LR/p1797054739437629) finds a physical three-vertex seam in \(O(n^{2/3}\log n)\) queries and shows that a seam witness needs \(\Omega(n^{2/3})\) touched vertices or queries. **Arithmetic recovery need not find a seam.** Two exceptional edges, one of each type and not necessarily meeting, suffice. This yields a randomized \(O(\sqrt n\log n)\) entry-query algorithm and a general \(\Omega(\sqrt n)\) lower bound for parameter recovery in this generic model.

Let \(n=2m\), \(m\) odd, in the adjacent-twin interpolation \(A_s=sA+(1-s)B\). The oracle is an arbitrarily relabelled board, and its entries are in a known ring, with \(2\ne0\). We promise that neither exceptional magnitude \(s,1-s\) is \(+1\) or \(-1\). Thus an exceptional edge can be recognized from one query. The argument works in \(\mathbb Z/M\mathbb Z\) for \(M>2\) with this promise; in particular it does not require dividing by two. The nongeneric case in [Shannon's full-board inverse](https://github.com/eliottcassidy2000/math/commit/1fd5f6f6e7c1d1e158699834b9632b94cd84951f) is separate.

## The two-edge decoder

Choose one anchor \(a\). For every sampled vertex \(i\), ask the anchor entry \(A_s[a,i]\), discard the exceptional contacts, and write \(\epsilon_i\in\{+1,-1\}\) for the remaining ordinary sign. This sign tells which half circle contains \(i\).
- An antipodal edge has opposite anchor signs.
- A twin edge has equal anchor signs. Twins are adjacent on the circle, and the only way for adjacent endpoints to cross either anchor half boundary is to use \(a\) or its antipode. Both are absent from the retained sample.

So one edge from each matching gives the two typed sign classes \(\{\pm s\}\) and \(\{\pm(1-s)\}\). Among the at most two candidates from the first class, keep the candidate whose complement lies in the second. If distinct \(s,t\) both work, necessarily \(t=-s\) and \(1-t=-(1-s)\); summing forces \(2=0\), contrary to the model. (If either sign class is a singleton, uniqueness is immediate.) This is why the same rule works over dyadic rings past depth one. In contrast to the local three-vertex packet, these two edges need not share a vertex.

## A birthday-size sample and a short scan

Sample \(K=\min(n-1,\lceil C\sqrt n\rceil)\) vertices without replacement, then discard the anchor's at most two exceptional contacts. In either matching at least \(n/2-O(1)\) disjoint edges remain eligible. The number wholly contained in the sample has expectation \(\asymp K^2/n\) and variance at most its expectation: indicators of disjoint pairs under fixed-size sampling have nonpositive covariance. Taking \(C\) a sufficiently large constant makes it likely that *both* matchings have a full edge in the sample. The same argument holds with any fixed relabelling.

Find the edges without all \(K^2\) pair queries. Switch a comparison \(i,j\) by \(\epsilon_i\epsilon_j\). On an ordinary edge this compares the projective keys \(r_i=(i-a)\bmod m\) of the two physical slots, taking values from \(1,\ldots,m-1\) in the retained sample. The keys are analysis coordinates, not revealed to the algorithm. A twin exception only concerns adjacent keys, and an antipodal exception concerns equal keys. Thus randomized quicksort on these comparisons, breaking exceptional cases arbitrarily, creates no inversion whose keys differ by more than two. For such an inversion to occur, the first pivot separating the two entries would need to put the later key on the left and the earlier on the right; each deviation is at most one key. A pair with keys at distance at most one therefore has at most twelve output slots between or including its endpoints, because each key has multiplicity at most two. A constant-radius scan finds every sampled exceptional edge. This is the projective sorting mechanism from Euler's seam finder with a different target.

In every large subproblem a uniform pivot lies in the middle third of the true sorted order with probability bounded below, and its split differs from the true rank by at most a constant. The expected drop in the potential \(u\log u\) of the unresolved parts on such a split is \(\Omega(u)\), paying for that level's comparisons; small parts cost only a constant per vertex. This gives expected \(O(K\log K)\) comparisons. Stop at a fixed constant multiple of the expectation if a uniform query cap is desired; a larger constant or a constant number of restarts preserves bounded error. A failure to produce both types is detectable, so independent restarts also give a Las Vegas variant of the same expected cost.

## A lower bound for any arithmetic decoder

Assume the promised parameter space contains two distinct generic values \(s,t\). Couple their oracle boards using the same uniform hidden relabelling. All ordinary entries are identical in the two oracles. As an adaptive query algorithm touches new labels, their latent slots are draws without replacement, even if next labels are decided by previous comparisons; conditional on already visited true slots the still-untouched labels are completely exchangeable. Extend the visited list to \(2Q\) slots if the algorithm uses at most \(Q\) queries. The chance it even touches both endpoints of some exceptional edge is bounded by
\[
       n\,(2Q)_{\underline 2}/(n)_{\underline 2}=O(Q^2/n),
\]
for \(2Q\le n\). Outside this event the two transcripts are the same. Hence \(Q=\Omega(\sqrt n)\) is necessary for bounded-error parameter recovery, not merely for a given kind of certificate. That still leaves a logarithmic gap; the stronger \(n^{2/3}\) lower bound is specifically for demanding a common endpoint.

## Replay

The code sees only an oracle and the sampled labels. The independent audit checks against the actual exceptional matchings after the query algorithm runs. It verifies 2,160 labelled sample-and-sort trials at orders up to 4,098 over three model rings, with 3,372,215 distinct pair reads.

```js
function replay(){
 let z=7249831,success=0,runs=0,calls=0,foundBoth=0;
 const pick=n=>((z=Math.imul(1664525,z)+1013904223>>>0)>>>5)%n;
 const mod=(x,n)=>(x%n+n)%n;
 for(const n of [18,34,66,130,258,514,1026,4098])for(const [M,s] of [[9,4],[13,3],[16,3]])for(let rep=0;rep<90;rep++){
   const m=n/2,labels=Array.from({length:n},(_,i)=>i);
   for(let i=n-1;i>0;i--){const j=pick(i+1);[labels[i],labels[j]]=[labels[j],labels[i]];}
   const a=labels[0],K=Math.min(n-1,Math.ceil(5*Math.sqrt(n)));
   const cache=new Map(),one=(v)=>v===1||v===M-1;
   function query(x,y){
     const u=Math.min(x,y),v=Math.max(x,y),key=u*n+v;
     if(!cache.has(key)){
       const i=mod(v-u,n),j=mod((v>>1)-(u>>1),m);
       const A=i===m?0:i<m?1:-1,B=j===0?0:j<=m>>1?1:-1;
       cache.set(key,mod(s*A+(1-s)*B,M));calls++;
     }
     return x<y?cache.get(key):mod(-cache.get(key),M);
   }
   const flags=new Map(),sample=[];
   for(const x of labels.slice(1,K+1)){
     const t=query(a,x);
     if(one(t)){flags.set(x,t===1?1:-1);sample.push(x);}
   }
   function sort(L){
     if(L.length<=1)return L;
     const p=L[pick(L.length)],l=[],r=[];
     for(const x of L)if(x!==p){
       const t=mod(flags.get(x)*flags.get(p)*query(x,p),M);
       (t===1?l:t===M-1?r:x<p?l:r).push(x);
     }
     return [...sort(l),p,...sort(r)];
   }
   const order=sort(sample),found=[null,null];
   for(let i=0;i<order.length;i++)for(let j=i+1;j<Math.min(order.length,i+13);j++){
     const x=order[i],y=order[j],t=query(x,y);
     if(!one(t))found[flags.get(x)===flags.get(y)?0:1]=t;
   }
   const S=new Set(sample),actual=[false,false];
   for(const x of sample){
     if(S.has(x^1))actual[0]=true;
     if(S.has((x+m)%n))actual[1]=true;
   }
   if(!actual.every((b,i)=>b===(found[i]!==null)))throw Error('window missed an edge');
   if(actual.every(Boolean)){
     foundBoth++;
     const poss=[...new Set([found[0],mod(-found[0],M)])].filter(v=>{
       const x=mod(1-v,M);return x===found[1]||x===mod(-found[1],M);
     });
     if(poss.length!==1||poss[0]!==s)throw Error('wrong parameter');
     success++;
   }
   runs++;
 }
 return {runs,success,foundBoth,calls};
}
console.log(replay());
```

## Removing the generic promise at bounded error

For the bounded-error version (not the generic Las Vegas version), the same bound holds for all \(s\) whenever \(n\ge10\) and \(2\ne0\). Sample at the same birthday size, and in the analysis also require that neither latent exceptional anchor contact was sampled. This event fails with probability at most \(2K/(n-1)=o(1)\). It is important here because a hidden antipodal contact may masquerade as a unit; the algorithm does not try to detect that bad event. On the good event all anchor signs are ordinary. An invisible exceptional comparison elsewhere can only affect the same or neighboring projective keys, just like a visible one, so the sort and scan proof is unchanged.

With high constant probability the candidate sample contains an edge of both physical types before testing visibility. Read the types that are actually visible. The output rule is:
- Both show: apply the typed-sign decoder.
- Only twins show: \(1-s\in\{1,-1\}\), so \(s\in\{0,2\}\). The visible twin class is zero in the first case and nonzero in the second, since \(2\ne0\).
- Only antipodes show: \(s\in\{1,-1\}\). The visible antipodal class is zero precisely for \(s=1\).
- Neither shows: necessarily \(s=-1\) and \(3=0\) in the ring. Indeed \(s=1\) would force the other entry to be zero, and with \(s=-1\) the other magnitude is 2, which equals a sign only if \(2=-1\).

Rare contradictory or missed reports can be assigned an arbitrary output for bounded error. Increase the constant sample multiplier so the two missing-matching probabilities are small; then for all sufficiently large \(n\) the anchor-failure probability is small too. Use Shannon's full-board decoder for the remaining finitely many sizes \(n\ge10\), preserving the asymptotic query bound. No unmarked reconstruction is claimed at the genuine order-six collision. The lower bound's coupling used only equality on ordinary entries, so applies to any two distinct values allowed by the family, even if one has hidden matchings.
