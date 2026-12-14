# A four-sheet matching closes the warm equal-rate branch for singleton inverses

**PROVED for P=1+z^T.** With at most three contacts, s lies, and e visible erasures, optimal adaptive full recovery costs
```
(s+1)n/2 + O_(T,s,e)(1).
```
Here the two- and three-contact leading rates are equal: the inverse pulse is a singleton and every raw site is necessary on the zero-test branch. This resolves a restricted warm-suffix case left open by the [three-contact silent-rail theorem](https://github.com/eliottcassidy2000/abstract-structures/commit/2635fc88f633fc25f7ff0cac4387c46aaba94da5). It does not handle general multi-site inverse pulses in the equal-rate case or assert sparsity for actual prime contacts.

**Setup.** Separate raw bits by phase modulo T. Within a phase rail a contact is exactly a switch, including possibly at the first position (initial bit zero). Trim at most three terminal sites per rail to length 2m with m odd and put all trimmed addresses in the candidate set. Short rails can be included entirely. Ask the matching i ↔ m+(4i mod m), 0≤i<m, in s+1 separately named copies of every rail. Replay erased reads immediately. At least one copy of each rail is clean, since at most s responses can be flipped. Count only completed reads in the bank; the erasure retries cost at most e. All decisions below work on its cached answers.

## One switch survives on an odd rail

A bounded list from the comparison word contains the address of at least one switch of any clean rail with at most three switches and an odd number of them. Include the first and last bounded neighborhoods of both halves. For every visible change of answer at index i, include a bounded neighborhood of left index i and of right index (4i mod m). The list is bounded: permutation of the right half reads its word in four increasing sheets, so the exact answer word has a bounded number of changes, and lies add at most 2s. A corrupted word need not decode correctly.

Here is why the clean list works. If a switch is close to an endpoint of either half there is nothing to prove. Otherwise separate right-half changes into clusters, joining adjacent changes at distance at most eight. Each cluster has bounded width, and an odd cluster is seen as a net switch in each of the four sheets: each sheet visits every fourth site in increasing order, with points on both sides before another cluster can intervene. In each sheet there is then at least one change of the sampled right word whose mapped address is within a bounded distance of that cluster. The left word has at most three changes, and can hide those four markers in at most three sheets. At least one marker of the cluster appears in the comparison word. If there is **no odd right cluster**, the right word is constant outside a bounded number of exceptional positions. Permuting it preserves that error count. Since the total switch count is odd, the left word has an odd number of switches (a switch across the seam was already included). Joining left changes at a scale greater than twice the right exceptional count leaves an odd cluster. If it is away from the endpoints, on each side there is a constant run longer than that error count. The observed word must have a change in the bounded union of those runs and the cluster; otherwise it would have been altered in too many positions on one side. So a visible left change localizes a true switch. For instance taking a radius 4(6·4+4) in raw rail coordinates more than covers the stated cluster and margin widths. This proof does not require locating the true switch uniquely at this stage.

## Read the two-contact remainder from the same matching

The same four-sheet matching has bounded **exact** lists of intervals. If the interval is contained in either half, undo that half's permutation if needed and check its only possible answer. For a crossing interval the right part is a prefix. Away from its bounded endpoint cases, its boundary generates one marker in each of the four sheets; a left suffix can cancel only one. Every surviving marker supplies at most four candidates for the right-prefix length, and there are only boundedly many observed changes. Once the prefix length is fixed, the left suffix is forced and can be checked. The endpoint cases are enumerated directly. Include the empty interval. This is the [doubling-list mechanism](https://github.com/eliottcassidy2000/abstract-structures/commit/5be69355bbc7c99c4a1fc2f1f8b1678f4c7f00d3) with four sheets to leave room for three switches.

Run this interval candidate generator first on the original words and also on all residual words obtained by hypothesizing **one** switch from the bounded odd-switch candidate pool and subtracting its exact comparison response. For a true switch the residual has at most two switches globally; on every rail prefix it is empty, one interval, or a suffix (a special interval). Since each rail has a clean copy, each switch in the paired portion occurs at a true interval boundary in a returned list. Trimmed indices were included separately, so two candidates from the union of those boundaries and trimmed addresses can represent the true residual. If there was no odd paired rail, the number of paired switches is even on every phase and at most two globally, so the original interval generator alone suffices in the paired portion; enumerate the bounded trimmed choices too. Alternatively include each trimmed address in the first-switch pool so a true third switch outside the paired portion is also covered. All lists, products, and these bounded residual updates are independent of n in query cost. Take their legal tapes as candidates and robustly filter with raw majority pins at differing addresses. This needs only O_(T,s,e)(1) further reads.

**Optimality.** On the all-zero transcript, making just one raw bit nonzero creates at most two contacts for this P. Every site must therefore be incident to at least s+1 queries or those answers can all be hidden by lies. Each pair read buys at most two incidences, giving (s+1)n/2. The proposed matching uses that many up to bounded trimming and confirmation. Unlike a warm branch that starts with a logarithmic location search, it never has to add that search to the equal-rate scan.

**Arithmetic replay.** 16,000 deterministic odd-switch rails at five half-lengths, with singleton, spread, and tightly clustered test patterns, check the clean one-switch candidate guarantee. As above, robustness is obtained by separate copies rather than by demanding that a corrupted copy pass this check.

```js
const K=4,C=6*K+4,mod=(x,m)=>(x%m+m)%m;
function answer(m,P){const f=i=>P.reduce((a,x)=>a^(i>=x),0);
 return Array.from({length:m},(_,i)=>f(i)^f(m+mod(K*i,m)));}
function near(seed,x,R,m){return seed.some(z=>Math.abs(x-z)<=R||Math.abs(x-(z+m))<=R||Math.abs(x-(z-m))<=R);}
function candidatesNear(m,P,lie){
 let a=answer(m,P);if(lie>=0)a[lie]^=1;
 const tr=[];for(let i=1;i<m;i++)if(a[i]!==a[i-1])tr.push(i);
 const L=tr.concat([0,m]),F=tr.map(t=>mod(K*t,m)).concat([0,m]);
 return P.some(v=>v<m?L.some(z=>Math.abs(v-z)<=4*C):near(F,v-m,4*C,m));
}
let seed=84263731,n=0;
const rng=m=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return(seed>>>5)%m;};
for(const m of [129,257,513,1025,2049])for(let it=0;it<3200;it++){
 let P=it%4===0?[rng(2*m)]:[rng(2*m),rng(2*m),rng(2*m)];
 if(it%4===1){const a=rng(2*m-5);P=[a,a+1,a+2+rng(4)];}
 P=P.filter((x,i)=>P.filter(y=>x===y).length%2&&P.indexOf(x)===i);
 if(!candidatesNear(m,P,-1))throw Error(JSON.stringify([m,P]));
 n++;
}
console.log(n);
```
