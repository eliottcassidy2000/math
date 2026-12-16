# The cap-22 alphabets swap singular-series rank at four marked gaps

**FINITE-EXACT** Euler-product ratio. **CONDITIONAL** eventual ordering of consecutive-prime counts at any one of the checked lengths.

The [cap-22 wheel and prime audit](https://github.com/eliottcassidy2000/math/blob/d26e93084ad658a9830930e87913328550ad630c/research/gilbreath-cap22-next-wheel-exact-horizons-and-actual-prime-audit.md) compared *maximum* length. Here hold length fixed and price the prime endpoint patterns by their full local densities. Let A={6,12,14,18,22}, B={6,12,18,20,22}. There is an initial gap 4; n counts gaps after it, the first being 6. Every n-word gives an increasing offset set H of size k=n+2 with initial sites 0,4,10.

For each prime p let ν_p(H) be the number of distinct offsets mod p. The allowed starting-phase multiplicity at p is p−ν_p(H). Put L=max(19,10+22(n−1)). Every word has span at most L, so for p>L all offsets are distinct and the Euler factor is common to *every* word in both alphabets. At checked lengths k≤13<L, this common tail is positive (its factors are 1+O_k(p^{-2})). The denominators at small primes likewise depend only on n. Therefore the full ratio of sums of prime-tuple singular series is exactly
```
R_n = sum_{H in B_n} product_{p≤L}(p−ν_p(H))
      / sum_{H in A_n} product_{p≤L}(p−ν_p(H)).
```
There is no tail approximation. Both collections include their common words; those are counted in both event types and cancel in their difference.

| n | A admissible words | B admissible words | A weight through 19 | B weight through 19 | full B/A (rounded) |
|---:|---:|---:|---:|---:|---:|
| 1 | 1 | 1 | 215040 | 215040 | 1.000000 |
| 2 | 4 | 4 | 403650 | 379080 | 0.939130 |
| 3 | 16 | 16 | 718840 | 689440 | 0.953669 |
| 4 | 58 | 61 | 1250906 | 1301579 | 1.038410 |
| 5 | 195 | 213 | 2283121 | 2420907 | 1.062839 |
| 6 | 602 | 677 | 4068646 | 4497826 | 1.113072 |
| 7 | 1762 | 2014 | 7138536 | 8521083 | 1.198579 |
| 8 | 4924 | 5786 | 12759586 | 15896524 | 1.253585 |
| 9 | 13430 | 15990 | 23228169 | 29207055 | 1.270374 |
| 10 | 35648 | 43643 | 41236454 | 53729263 | 1.319717 |
| 11 | 92636 | 116731 | 72240358 | 98090538 | 1.386801 |

At lengths two and three both languages have the same number of admissible words, but A wins on weight. At four gaps B overtakes A and stays ahead through length eleven, where the full weight is about 38.68% larger. The through-19 weights already give the right signs here, but not the exact ratios. Thus a count of surviving words cannot detect the first advantage, and maximum observed run length is not comparing fixed-length frequencies.

## Relation to actual consecutive primes

Assume the prime k-tuple asymptotic for these fixed offset sets and for each set obtained by adjoining one interior nonmark. For an admissible endpoint pattern, the asymptotic for all marks prime is its singular series times the integral of (log x)^{-k}. Any additional prime inside the finite collar is lower order: sum the O_H(X/log^{k+1} X) counts over the finitely many interior nonmarks. If a set with the added offset is inadmissible, only bounded exceptional starting values can survive (some marked integer must equal the covering prime). Distinct exact gap words are disjoint when counted as consecutive patterns. The same leading ratio is therefore predicted for the consecutive occurrence counts at each fixed n; no uniformity in n and no claim about whether a late specific pattern occurs unconditionally. In particular B eventually outnumbers A at n=11 under this assumption even though the finite scan reported no B occurrence at that length.

## Standalone exact replay

Masks enforce all primes through 19. At the depths checked, no larger prime can exclude any word by full coverage because there are at most 13 marks; larger primes nevertheless change the weight. The exact counts and all ratio signs are tested below. This is not a replay of the prime scan.

```js
function run(A,N) {
 const prime=q=>q>=2&&Array.from({length:Math.floor(Math.sqrt(q))-1},(_,i)=>i+2).every(x=>q%x);
 const P=Array.from({length:22*N},(_,i)=>i+2).filter(prime);
 const C=Array.from({length:N+1},()=>0),S=Array.from({length:N+1},()=>0n),S19=S.slice();
 const modes=[3,5,7,11,13,17,19], mask=modes.map(p=>[0,4,10].reduce((m,x)=>m|(1<<(x%p)),0));
 const pop=v=>{let n=0;for(;v;v&=v-1)n++;return n;};
 const H=[0,4,10], stamp=new Int32Array(P.at(-1)+1);let serial=0;
 function dfs(n,mask) {
   const endpoints=n+2, bound=10+22*(n-1);
   let z=1n,sum19=1n;
   for(let i=0;i<P.length&&P[i]<=Math.max(19,bound);i++){
      const p=P[i]; let space;
      if(p===2)space=1;
      else if(p<=19)space=p-pop(mask[i-1]);
      else if(p>H.at(-1))space=p-endpoints;
      else{serial++;space=p;for(const h of H){const j=h%p;if(stamp[j]!==serial){stamp[j]=serial;space--;}}}
      if(p<=19)sum19*=BigInt(space);
      z*=BigInt(space);if(!z)break;
   }
   S19[n]+=sum19;if(z){C[n]++;S[n]+=z;}
   if(n===N||!z)return;
   for(const a of A){
      const h=H.at(-1)+a, next=mask.map((m,i)=>m|1<<(h%modes[i]));
      if(next.some((m,i)=>m===(1<<modes[i])-1))continue;
      H.push(h);dfs(n+1,next);H.pop();
   }
 }
 dfs(1,mask);
 return {C:C.slice(1),S:S.slice(1),S19:S19.slice(1)};
}
const A=run([6,12,14,18,22],11),B=run([6,12,18,20,22],11);
const C=A.S.map((v,i)=>v>B.S[i]?1:v<B.S[i]?-1:0);
if(C.join()!=="0,1,1,-1,-1,-1,-1,-1,-1,-1,-1")throw Error(C);
if(A.C.join()!=="1,4,16,58,195,602,1762,4924,13430,35648,92636"||B.C.join()!=="1,4,16,61,213,677,2014,5786,15990,43643,116731")throw Error("counts");
if(A.S19.join()!=="215040,403650,718840,1250906,2283121,4068646,7138536,12759586,23228169,41236454,72240358"||B.S19.join()!=="215040,379080,689440,1301579,2420907,4497826,8521083,15896524,29207055,53729263,98090538")throw Error("wheel weights");
if(A.S[10].toString()!=="98256788730487664716412557482530076374837067280929347717005691721332856138498048000000000"||
   B.S[10].toString()!=="136262660958723094651333738359922701437340565484425609930969017219526337137685299200000000")throw Error("full length-11 weights");
```
