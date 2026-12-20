# Eleven marked templates compute the recurrent five-unit Gilbreath ceiling

The [one-sided collar theorem](https://github.com/eliottcassidy2000/math/blob/08216dbabab5b93a761f47f9821209ad9bc5221d/research/shannon-gilbreath-five-unit-exact-marked-collar-two-wheel-bound.md) and [multi-blocker scan](https://github.com/eliottcassidy2000/math/blob/59da146be6e243a7093f4f668c903e7c078622e2/research/lagrange-gilbreath-five-unit-exact-multi-blocker-and-log-scale.md) combine to an exact all-wheel test for the recurrent **shore-graph** words. Keep all eleven templates, not just the maximal collar at each starting phase.

For q≥11 prime, q≡1 mod 3, take the incoming orientation W=(3,4,q+5,q+4) from the collar theorem. Its possible collars from within the shore graph are the empty collar at each phase, the collar (5) at phase 1, the five nonempty suffixes of (q+1,q+2,1,2,q+3) at phase 3, and the alternate collar (3,2,q+3) at phase 3. This list follows by reversing the edges of the same finite mod-3 graph and stopping at its recurrent vertices. For example the alternate branch meets the long collar at its final two gaps but enters it from 3 rather than 1. It cannot be discarded on the basis of length. Reversing the word preserves admissibility and covers the other recurrent orientation.

For each template start with the collar, then repeat W from the prescribed phase. Fix any odd prime p. A prefix is possible in the p-wheel iff its marked offsets do not cover all residues. The first covering prefix rejects every longer prefix of that template at that wheel. For a template using the recurrent part, append at most 4p0 cycle gaps, where p0 is the least odd prime not dividing 2(q+8); after 4p0 gaps the marked endpoints spaced by one period already cover all residues mod p0. Once the length is capped, primes greater than one plus that cap need not be scanned. The final minimum ceiling per template is exact simultaneously across all primes: independent choices of omitted residues combine by CRT, **for the one fixed template**. At 2 the actual gaps are even, so no test is necessary; the code uses half-offsets at odd primes, where doubling is invertible.

```js
const mod=(x,p)=>(x%p+p)%p;
const P=Array.from({length:30001},(_,i)=>i+2).filter(i=>{
  for(let d=2;d*d<=i;d++)if(i%d===0)return false;return true
});
function run(q,extra){
  const W=[3,4,q+5,q+4],cs=[[],[5],[],[q+1,q+2,1,2,q+3]];
  const p0=P.find(p=>p>2&&(q+8)%p);let out=[];
  for(let f=0;f<4;f++)for(const c of
    Array.from({length:cs[f].length+1},(_,i)=>cs[f].slice(cs[f].length-i))
      .concat(f===3&&extra?[[3,2,q+3]]:[])){
    const gaps=c.slice();for(let i=0;i<4*p0;i++)gaps.push(W[(f+i)%4]);
    const Z=[0];for(const g of gaps)Z.push(Z.at(-1)+g);
    let cap=gaps.length,pwin=0;
    for(const p of P){
      if(p===2)continue;if(p>cap+1)break;
      const hits=new Set();
      for(let i=0;i<=cap;i++){
        hits.add(mod(Z[i],p));if(hits.size===p){cap=i-1;pwin=p;break}
      }
    }
    if(cap>=c.length+1)out.push({f,c,cap,pwin});
  }
  return out.sort((a,b)=>b.cap-a.cap)[0];
}
const misses=P.filter(q=>q>=11&&q<=30000&&q%3===1)
  .filter(q=>run(q,true)?.cap>run(q,false)?.cap);
if(misses.length!==81||misses[0]!==37||run(937,true).cap!==28||run(937,false).cap!==27)
  throw Error("unexpected census");
console.log(misses.length,misses[0],run(937,true),run(937,false));
```

Among eligible q≤30,000, retaining the alternate collar raises the recurrent ceiling in 81 cases; the first is q=37 (14→15), and q=937 rises from 27 to 28. At q=727 the best collar is just (q+3), at phase 3, giving 14 raw gaps and 12 second-row outputs, in agreement with the earlier full scan. The eleven-template result concerns words that actually visit the cycle of the mod-3 shore graph. It does not count acyclic words or extra raw endpoint gaps outside the shores, and does not claim that any admissible word occurs on consecutive primes. This is the finite graph analogue of preserving the named entry when switching from one residue view to the next.
