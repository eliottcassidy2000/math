# Eight intercept witnesses are necessary and sufficient for the quartic eight-core switch

Use the wheel, eight original offsets, eight added offsets, and arbitrary mod-13 alias duplication of the [joint switch theorem](https://github.com/eliottcassidy2000/math/blob/deb4b6d11e381fd53c96c1d680450f42717969fa/research/gilbreath-quartic-eight-core-four-conflict-alias-switch.md). That theorem gives twelve minimal forbidden markings. This follow-up determines *which intercepts* detect them and the exact size of a fixed intercept test bank. These are modular stopping results, not assertions about consecutive primes.

## CRT address of each obstruction

Group the owners as (d,d+30) with d=0,2,6,8. Their corresponding new offsets are d+60 and d−30. Let x=b+d, where b is the intercept. The pair of new offsets fails to admit a common checkpoint exactly at x≡4 mod 15. Within that band the forbidden marking consisting of a duplicated owner and its own new offset fails precisely in these two cases:

| Owner | Condition within x≡4 mod 15 |
| --- | --- |
| d | x≡3 mod 13, or x mod 11 in {3,10} and x mod 13 in {0,12} |
| d+30 | x≡11 mod 13, or x mod 11 in {0,7} and x mod 13 in {2,12} |

The four bands are disjoint. In each band the two displayed subpatterns are also disjoint: the only shared exceptional mod-13 value is 12, and the exceptional mod-11 sets do not intersect. Of the 143 intercepts in each band modulo 2145, 15 witness the first duplicate/new failure and 15 witness the second. The other 113 witness only the two-new-offset conflict. The remaining 1573 intercepts witness none of the twelve minimal failures.

One direction of the common-pair obstruction is visible before the replay: when x≡4 mod 15, neither 3 nor 5 can divide either new track, since the required f(j) values mod 3 and 5 would be 2 and 1, respectively, both absent. The two new offsets differ by 90, a unit at 7, 11 and 13. In the same band the grouped original owners cannot be covered by 3 or 5 either. For these four named offsets 7, 11 and 13 divide none of their six pairwise differences (30, 60 or 90). Thus those three primes cannot kill all four named offsets. The reverse implication and the finer alias subpatterns are checked by the exact named-shift replay below.

## The optimal bank and erasure law

Each of the eight duplicate/new failures needs an intercept from its own disjoint 15-element class, and seeing all eight automatically sees all four two-new-offset conflicts. Legal markings pass every intercept. Thus an intercept subset certifies the full switch law iff it meets all eight witness classes. Eight intercepts are necessary and sufficient, and there are 15^8 = 2,562,890,625 minimum banks modulo 2145. The bank {86,88,92,94,146,148,152,154} has the smallest possible largest representative in [0,2144].

For e erasures of distinct intercepts, the minimum bank is 8(e+1) for 0≤e≤14, and no distinct-intercept bank can tolerate e≥15. More generally the ordinary generating function for bank size is

    (1+z)^2025 ((1+z)^15−1)^8.

For e erasures substitute the degree-(e+1) and higher part of (1+z)^15 for each of the eight factors. The comparison is of fixed intercept tests for the same wheel, not a bound on checkpoint time or on arithmetic prime runs.

## Exact replay

For each shift s covering the core record its base-prime owner coverage and its full new-offset coverage. A duplicate must be killed by the base bank: two mod-13 lifts of that offset cannot both be killed by 13, and one base-prime kill covers all such lifts. For each b the CRT solvability of f(j)=s−b retains exactly the possible shifts. The replay checks the named minimal forbidden masks only; sufficiency against arbitrary markings uses the supplied joint switch theorem. Mod 7, f permutes the residues, so b depends only on its residue modulo 2145.

```js
const D=[0,2,6,8,30,32,36,38], N=[60,62,66,68,-30,-28,-24,-22];
const P=[3,5,7,11,13], mod=(x,p)=>(x%p+p)%p;
const kill=(s,d,p)=>mod(s+d,p)===0;
const V=P.map(p=>new Set(Array.from({length:p},(_,j)=>(j**4+3*j)%p)));
const shifts=[];
for(let s=0;s<15015;s++){
 if(!D.every(d=>P.some(p=>kill(s,d,p))))continue;
 let marks=0;
 for(let i=0;i<8;i++){
  if(P.slice(0,4).some(p=>kill(s,D[i],p)))marks|=1<<i;
  if(P.some(p=>kill(s,N[i],p)))marks|=1<<(8+i);
 }
 shifts.push([s,marks]);
}
if(shifts.length!==224 || V[2].size!==7)throw Error('wheel');
const bad=Array.from({length:2145},(_,b)=>{
 const live=shifts.filter(([s])=>P.every((p,i)=>V[i].has(mod(s-b,p))));
 if(!live.length)throw Error('empty core');
 const lacks=mask=>!live.some(([,u])=>(u&mask)===mask);
 const A=Array.from({length:8},(_,i)=>lacks(257<<i));
 const C=Array.from({length:4},(_,i)=>lacks(0x1100<<i));
 return {A,C};
});
const owner=[0,2,6,8];
const tally=Array.from({length:4},()=>[0,0,0]);
for(let b=0;b<2145;b++)for(let i=0;i<4;i++){
 const {A,C}=bad[b], x=mod(b+owner[i],2145);
 const L=mod(x,13)===3 ||
   ([3,10].includes(mod(x,11))&&[0,12].includes(mod(x,13)));
 const R=mod(x,13)===11 ||
   ([0,7].includes(mod(x,11))&&[2,12].includes(mod(x,13)));
 const band=mod(x,15)===4;
 if(C[i]!==band || A[i]!== (band&&L) || A[i+4]!== (band&&R) ||
    (A[i]&&A[i+4]))throw Error('CRT');
 if(band)tally[i][A[i]?0:A[i+4]?1:2]++;
}
if(tally.some(row=>row.join()!=='15,15,113'))throw Error('counts');
```
