# Two lies in adaptive physical-edge repair: the exact small support census

Use [Euclid's physical-edge model](https://github.com/eliottcassidy2000/math/commit/559ae2da1eb6d9cce43e91b713e1b407965569eb): dimension \(g-1\) bits, with h supported vertices and k=g−h outside. Inside reads ask pair parities of labels on K_h modulo common complement. Each outside bit is available individually; outside–outside reads are constant. Restrict to binary count errors at these physical edges, not arbitrary parity masks. The exact two-lie worst-case budgets in ambient rank at most six are:

| g | Costs in order h=1,…,g |
|---:|---|
| 2 | 5, 5 |
| 3 | 8, 8, 8 |
| 4 | 11, 11, 10, 9 |
| 5 | 14, 14, 13, 11, 10 |
| 6 | 17, 17, 16, 14, 13, 12 |

For example K6 with full support reaches the ordinary binary sphere bound at 12, whereas support four on the same six coordinates needs 14. The fixed full-support bank in rank six needs at least 15 edges, since every singleton cut needs five reads for distance five and the degrees sum to twice the number of reads. For the complete two-lie model at larger even full support compare [Erdős's construction and lower bound](https://github.com/eliottcassidy2000/math/commit/6c8276032d167907bf7e906efb49133cfe103734). No all-rank two-lie formula for partial support is asserted here.

## An all-budget solution when the informative coordinates are independent

Supports one and two give only independent singleton reads: with support two the sole internal edge is just one further independent coordinate. If \(m=g-1>0\) bits are measured this way and s lies are allowed, the exact worst-case cost is \((s+1)m+s\).

For the upper bound, ask each bit until one value has been reported s+1 times. It must be true. Exactly s+1 truthful reports are then spent on each bit and at most s false reports in total. For the lower bound, follow the all-zero truthful transcript to the first query at which all bits have been queried at least s+1 times. This must happen before the algorithm commits, since otherwise a low-count coordinate could be flipped without exceeding the lie allowance. This query comes no sooner than \((s+1)m\). Change just the reply to this last first-completion query. The zero word now has s−1 lies left, and the word with just that coordinate flipped has zero lies left. Continue answering as the latter word. Even when every query distinguishes the two alternatives, their ambiguity persists for s−1 further queries; at least s are required. The clean case s=0 follows directly. Announced erasures add exactly their number: repeat erased attempts for the upper bound, erase the first attempts for the lower bound.

## Runnable finite minimax certificate

For case g≤6 each candidate can be a bit of a 32-bit mask. The state is the disjoint pairwise list of three masks, one per number of lies already spent. A response keeps the matching subset of each mask and adds the mismatching subset of the preceding mask. A state is won at horizon n if some physical query has both successor states won at n−1. The sphere-bound pruning is valid for adaptive queries because every choice of up to the remaining number of lie positions gives a distinct padded binary reply word for the same candidate, and different candidates' reply sets must be disjoint. Noninformative edges cannot improve the answer: they can be simulated without a query by always supplying their truthful constant.

    const pop=x=>{let t=0;for(;x;x&=x-1)++t;return t};
    function exact(g,h) {
      const N=1<<(g-1), all=(2**N-1)>>>0, lines=[];
      for(let i=0;i<h;i++) for(let j=i+1;j<h;j++)
        lines.push((1<<(j-1))^(i?1<<(i-1):0));
      for(let j=h;j<g;j++) lines.push(1<<(j-1));
      const rows=lines.map(l=>{
        let r=0; for(let x=0;x<N;x++) if(pop(x&l)&1) r|=1<<x;
        return r>>>0;
      });
      const score=(a,n)=>pop(a[0])*(1+n+n*(n-1)/2)+pop(a[1])*(1+n)+pop(a[2]);
      const memo=new Map();
      function win(a,n) {
        if(a.reduce((z,v)=>z+pop(v),0)<=1) return true;
        if(n===0||score(a,n)>2**n) return false;
        const key=n+"|"+a.join(",");
        if(memo.has(key)) return memo.get(key);
        const children=rows.map(r=>[r,~r].map(b=>
          a.map((v,i)=>((v&b)|(i?(a[i-1]&~b):0))>>>0)));
        children.sort((a,b)=>Math.max(...a.map(x=>score(x,n-1)))-
                             Math.max(...b.map(x=>score(x,n-1))));
        const ok=children.some(pair=>
          pair.sort((a,b)=>score(b,n-1)-score(a,n-1)).every(x=>win(x,n-1)));
        memo.set(key,ok); return ok;
      }
      for(let n=0;;n++) if(win([all,0,0],n)) return n;
    }
    const table=[[5,5],[8,8,8],[11,11,10,9],[14,14,13,11,10],[17,17,16,14,13,12]];
    for(let g=2;g<=6;g++)for(let h=1;h<=g;h++)
      if(exact(g,h)!==table[g-2][h-1]) throw Error("support cost");
