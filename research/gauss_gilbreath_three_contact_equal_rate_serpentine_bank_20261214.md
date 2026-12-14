# Equal-rate three-contact recovery with constant overhead

**Theorem.** For each fixed binary causal stencil G with G(0)=1, and fixed lie and erasure budgets s,e, optimal adaptive raw-tape recovery for at most three contacts costs
```
(1/2) ρ_(3,s+1) n + O_(G,s,e)(1),
```
where ρ is the periodic compact-witness raw pin-multicover density. There is no required gap between the two- and three-contact densities. This fills the warm-terminal case left in [Riemann's three-contact recovery](https://github.com/eliottcassidy2000/math/commit/aa01f77d333aa21bc9aadd3cc7230d2b37f8658f). Our [original cached recovery](https://github.com/eliottcassidy2000/math/commit/c41552aa9111869224b2988705f389b18d398ee0) gave logarithmic overhead in general. Use the same carrier, terminal-state convention, and periodic compact-witness bank as in those notes.

## A matching with two compatible jobs

Write a rail word x in two halves of length m. Pair i in the first half with m+P(i) in the second. Construct the permutation P by listing residues 0 mod 3 in decreasing order, residues 1 mod 3 in increasing order, and residues 2 mod 3 in decreasing order. A bounded-size rail can just be read. For m≥3, P(0) is within two of m−1, P(m−1) within two of 0, and consecutive P-values differ by at most three, including the two turns. This last condition is what a modular doubling wrap does not provide. Two observations are needed.

**1. A warm rail carries an in-bank contact search.** Define y_i=x_i XOR x_(m+P(i)). The phase value before the input is zero. Suppose the terminal phase on the chosen rail is one. Test the first and last comparison robustly. If y_0=0, then either the first sample has already changed from zero, or the paired sample near the right end still differs from the measured terminal one. Either certifies an actual contact in a bounded end window (the rail spacing and terminal-state width are fixed). If y_(m−1)=1, the two tested samples lie within three rail strides across the midpoint and certify a contact there. Otherwise y_0=1 and y_(m−1)=0. Bisect indices with unlike observed answers until two compared indices are adjacent. No monotonicity assumption is used. Verify these two replies robustly. If one was wrong, repair its cache entry and restart, never re-buying a first comparison. There are at most s such restarts and at most 2(s+1) robust endpoint audits. On a verified transition either neighboring first-half bits differ or the two second-half bits differ; in the latter case those indices are at distance at most three. A bounded number of robust raw pins reads the actual stencil contacts in these windows. Erasures can be retried immediately, at additive cost ≤e. This phase can buy O_(s)(log n) distinct comparisons, *all of which belong to the scan bank itself*.

**2. The same matching gives bounded noisy lists for single long intervals.** A word supported inside one half gives an ordinary interval, after undoing the permutation for the right half. With ≤s lies, a long interval has surviving ones near each endpoint, among the first and last s+1 observed ones. A crossing interval is a left suffix XOR the permuted right prefix of length b. If b or m−b is at most 12(s+2), enumerate b directly. Otherwise each of the three monotone residue runs has an interior right-prefix boundary, and all are separated from their run endpoints by more than 2s+1. A left suffix has one boundary, so at least one right-prefix boundary has clean constant runs of length s+1 on both sides. A recorded transition must lie within s+1 of it. The true comparison word has at most a constant number of transitions (three branch interiors, two turns, and the left boundary), and lies add at most 2s more. Each candidate observed transition, identified with one of the monotone runs, gives only O_s(1) choices for b, since P has slope ±3 there. Once b is fixed, XOR away its prefix and check suffix distances: any two resulting feasible suffix starts differ by at most 2s. Exact Hamming checking gives a bounded list. This proves the precise input that the silent decoder needs without requiring the modular doubling permutation.

The other local input to the silent decoder is an anchor for short pulses. Audit all sampled pins within 2s+O(1) indices of the rail midpoint, plus unmatched end sites. With these constant audits, no unaudited comparison can hide a short interval by putting both endpoints in it: endpoints lie in opposite halves, and a pair that close must lie at the midpoint. If an audited site is occupied, it already gives an anchor. Otherwise a short active tape hits at least s+1 paired endpoints by the multicover, all detected before the s lies act. When all occupied intervals are short, the intercontact gaps are bounded exactly as in Riemann's argument: with at most three contacts and terminal silence, each intercontact gap carries one inverse pulse pattern, and every full pulse meets the periodic bank. The contact span is then bounded. A surviving positive comparison or audited pin yields a bounded list of two candidate contacts. In the long case, the two ends of a decoded interval supply such a list. Subtract each candidate pair from the cached replies, and run the suffix version of the interval decoder for the at-most-one residual contact. Filter the resulting bounded candidate list using robust raw reads. Thus the very same bank, with these two matching observations and constant boundary audits, decodes every terminal-silent tape with at most three contacts at its scan cost.

## Decision tree: the logarithmic branch either reuses queries or never buys the scan

Let σ be the verified terminal state and call it *atomic* if it equals the terminal phase signature of one contact (a fixed table of phase shifts of the inverse pulse). A lone contact never has zero terminal state. Terminal signatures add over F₂.

1. If σ=0, run the just-described silent decoder.
2. If σ is nonzero and nonatomic, locate and subtract a contact by protected state bisection. The remaining terminal state is still nonzero, since the removed signature was atomic. Locate and remove another by the same search. There is now at most one left; its nonzero state, if any, is again searchable. Total O(log n), and no bank was bought.
3. If σ is atomic, choose a periodically sampled rail on which this signature is one. Such a rail exists: the two-contact compact pulse B=(1+z^T)/G with that phase has its support met by the pin multicover; repeating its phase across the period gives an occupied rail. Use observation 1 to locate a contact before committing to a linear scan. Subtract this true contact. If the new terminal state is nonzero, protected state bisection locates one more and the final possible singleton, for total O(log n) with no scan completion. If the new terminal state is zero, finish the very same bank and use its silent decoder on the residual two-contact tape. All first comparison reads from the preliminary search are retained, with the removed contact's known contribution subtracted. The search added only its constant audits to the eventual scan bill.

The all-zero branch is the lower bound as in the earlier pin-multicover theorem: every compact witness needs at least s+1 distinguishing replies there; each query uses at most two endpoints. Terminal and seam boundaries affect only O(1) sites. No part of the inference assumes two-contact < three-contact pricing. No claim about four contacts or actual prime gaps is made.

## Three archive prompts

- [Berggren signed C4 holonomy](https://github.com/eliottcassidy2000/math/commit/9afb6390d669d03fe33906f653e724da2757bb54): a direction-reversing step can preserve the essential witness through a cyclic/phase coordinate change.
- [Lonely Runner size-preserving response staircase](https://github.com/eliottcassidy2000/math/commit/a5cd977ea9f15bb826da31b6cd9d23b1e240edc2): rearrange a fixed-size bank rather than paying for a second one.
- [Farey/Mandelbrot phase addresses](https://github.com/eliottcassidy2000/math/commit/836cb689df8f365bf6e0b9aca036501331c50cba): keep itinerary order and phase-class information separate; used here as an analogy, not an imported result.

## Finite replay of warm localization

The test exhausts warm words with three switches, including canceling coincident switches, for the listed rail sizes; on the bisection branch it inserts each possible single lie and also checks the clean input. It checks the permutation, locality, and audit correction (not a substitute for the noisy long-list proof). Expected 18 rails, 58,719 warm words, and 734,859 search transcripts.

```js
function braid(m){
 return [0,1,2].flatMap(r=>{
  const a=[];for(let i=r;i<m;i+=3)a.push(i);
  return r%2?a:a.reverse();
 });
}
let rails=0,warm=0,searches=0,maxAudits=0;
for(let m=3;m<=20;m++){let P=braid(m);
 if(new Set(P).size!==m||P[0]<m-3||P.at(-1)>2||
    P.slice(1).some((p,i)=>Math.abs(p-P[i])>3))throw Error("braid");
 rails++;
 for(let a=1;a<2*m;a++)for(let b=a;b<2*m;b++)for(let c=b;c<2*m;c++){
  let x=Array.from({length:2*m},(_,i)=>(+(i>=a))^(+(i>=b))^(+(i>=c)));
  let y=P.map((j,i)=>x[i]^x[m+j]); warm++;
  if(y[0]===0){
   if(2*m-(m+P[0])>3||x[m+P[0]]!==0)throw Error("outer");
   continue;
  }
  if(y.at(-1)===1){
   if(m+P.at(-1)-(m-1)>3||x[m-1]===x[m+P.at(-1)])throw Error("middle");
   continue;
  }
  for(let lie=-1;lie<m;lie++){
   const cache=new Map([[0,y[0]],[m-1,y[m-1]]]);let audits=0;
   for(;;){
    let l=0,r=m-1;
    while(r-l>1){let j=(l+r)>>1;
     if(!cache.has(j))cache.set(j,y[j]^(+(j===lie)));
     if(cache.get(j)===cache.get(l))l=j;else r=j;
    }
    audits+=2;
    if(cache.get(l)!==y[l]||cache.get(r)!==y[r]){
     cache.set(l,y[l]);cache.set(r,y[r]);continue;
    }
    if(!((x[l]!==x[r])||(x[m+P[l]]!==x[m+P[r]])))throw Error("local");
    maxAudits=Math.max(audits,maxAudits);searches++;break;
   }
  }
 }
}
console.log({rails,warm,searches,maxAudits});
```
