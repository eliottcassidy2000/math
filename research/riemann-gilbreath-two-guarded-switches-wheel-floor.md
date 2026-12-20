# Two independent guarded Gilbreath swaps: exact span-104 wheel floor

Use the [two-fold guard condition](https://github.com/eliottcassidy2000/abstract-structures/blob/10c58f0d1244223846992e6506bc2d7fe767fcb9/abstract-concepts/erdos935-fourth-binary-phase-gap-guarded-gilbreath.md), not the earlier one-fold shared-gap model. A block has gaps (g,m,s−d,s+d,m,h) with s=m±2d and both g,h in {m−2d,m+2d}. Swap the middle two entries. Glue the last guard of block one to the first of block two.

The smallest span for which all four selected 12-site patterns pass their own prime wheels is **104**. At that span the unique pair uses identical (m,s,d,g,h)=(12,8,2,8,8). The two movable sites are 26 or 30 and 74 or 78; fixed anchor offsets are 0,8,20,36,48,56,68,84,96,104. Their entire 14-site union also passes every prime wheel: check primes through 13, larger primes cannot be covered. The second folded gap tape is (2,2,2,2,0,2,2,2,2) for all four choices.

Here is the complete floor replay. Any pair of total span ≤104 has each block span at most 104, and its even gaps force m and d even. Every larger start than 13 needs to pass these wheels: a prime divisor ≤13 would otherwise rule out all translations. For starts 2,3,5,7,11,13, direct inspection of the first six gaps rules out the first guarded block. The bounds on m,d in this program cover all permitted positive gaps.

    const C=[], N=104;
    for(let m=2;m<=N;m+=2)for(let d=2;d<=N;d+=2)
      for(const s of [m-2*d,m+2*d])if(s>d)
        for(const g of [m-2*d,m+2*d])for(const h of [m-2*d,m+2*d]){
          const len=g+h+2*(m+s);
          if(g>0&&h>0&&len<=N) C.push({m,d,s,g,h,len});
        }
    const ok=o=>[2,3,5,7,11,13].every(p=>new Set(o.map(x=>x%p)).size<p);
    function offsets(a,b,i){
      const v=(i&1)?a.d:-a.d, w=(i&2)?b.d:-b.d;
      const g=[a.g,a.m,a.s+v,a.s-v,a.m,a.h,b.m,b.s+w,b.s-w,b.m,b.h], o=[0];
      for(const x of g)o.push(o[o.length-1]+x);
      return o;
    }
    for(const a of C)for(const b of C)
      if(a.h===b.g&&a.len+b.len-a.h<=N){
        const O=[0,1,2,3].map(i=>offsets(a,b,i));
        if(O.every(ok))console.log(a,b,ok(O.flat()));
      }

This also shows the earlier mod-five veto was specific to its 10-guard block. If genuinely different blocks are desired, an admissible span-170 example uses (m,s,d,g,h)=(6,14,4,14,14) then (30,14,8,14,14). The union offsets are 0,14,20,30,38,48,54,68,98,104,120,126,156,170.

**Actual-prime check:** a complete consecutive-prime scan with all twelve points at most 50,000,000 found no matching double guarded pattern at *any* span (checked both swap conditions and the common guard). Thus neither example claims an actual prime cube. Conditionally on Dickson's conjecture, every admissible mask can be made consecutive: assign each unselected even site a distinct fresh prime larger than the span, combine those forced composites by CRT, and apply the conjecture to the selected linear forms in that progression. Admissibility survives at fresh primes because selected offsets differ from the omitted site, and at other primes because the pattern already passed their wheels.
