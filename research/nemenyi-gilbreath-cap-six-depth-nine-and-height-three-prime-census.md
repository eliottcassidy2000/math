# Cap-six prime census through 200 million: a depth-nine height-four cone

For actual consecutive odd primes with all gaps at most 12 and final prime at most 200,000,000, the deepest occurrences of exact half-gap heights 4, 3, and 2 are at depths **9, 11, and 14** respectively. Each depth maximum has exactly one window in the scan. The depth-nine height-four witness begins at **107,599,747**, just beyond the earlier [100-million census](https://github.com/eliottcassidy2000/math/blob/08889bd48d02f6f9b1fcf71e2854a73e8b3ace61/research/littlewood-gilbreath-cap-six-height-four-prime-census.md). The unrestricted-prime [cap-six cutoff at depth 28](https://github.com/eliottcassidy2000/abstract-structures/blob/551b138042e63922913aef0e5915dffb9a295fc1/concepts/local-update-global-read/gilbreath-cap-six-height-four-excluded-at-depth-twenty-eight.md) is not improved by this bounded scan.

```
height 4:
107599747 107599753 107599757 107599759 107599763 107599769 107599777 107599787 107599799 107599801 107599813
height 3:
128939 128941 128951 128959 128969 128971 128981 128983 128987 128993 129001 129011 129023
height 2:
156764071 156764077 156764081 156764087 156764099 156764107 156764119 156764131 156764137 156764143 156764147 156764149 156764161 156764173 156764177 156764189
```

The new height-four witness has half-gap word `3212345616`. Starting at apex 4 and tracing back seven rows along the higher parent gives orientations L,R,R,R,R,R,R (L means the higher parent is on the left). In each case the other parent is zero. Deep persistence does not require following the same side throughout. The last four levels with height 3 have counts 86,16,4,1 at depths 8–11. Heights 4 at depths 8 and 9 have counts 11 and 1. The height-two maximum does not occur on the deepest height-three window.

## Replay

Generate primes with an odd-only Eratosthenes sieve. Clear the edge register whenever a gap exceeds 12. If the next half-gap is g, its right edge starts at g. At depth d, its parent on the left is the *old* right edge entry at d−1. Replace each entry after saving it and propagate using absolute difference. This enumerates each capped prime cone once, at its unique final prime; it does not need to construct the full triangular table. In this scan 5,503,690 positive gaps entered the capped register. Trial division of every integer from each listed start through end, plus independent full-triangle replay, checks the three witnesses separately from the scan.

```js
const scan = N=>{const C=new Uint8Array((N>>1)+1);for(let p=3;p*p<=N;p+=2)if(!C[p>>1])for(let z=p*p;z<=N;z+=2*p)C[z>>1]=1;
let P=[3], E=[], best=[-1,-1,-1,-1,-1,-1,-1],ex=best.map(()=>[]), cnt=best.map(()=>new Uint32Array(1000)),er=0,prev=3; for(let p=5;p<=N;p+=2)if(!C[p>>1]){let g=(p-prev)>>1;prev=p;if(g>6){P=[p];E=[];continue;}P.push(p);let y=g;for(let d=0;d<=E.length;d++){cnt[y][d]++;if(d>best[y]){best[y]=d;ex[y]=[P.slice(-d-2)]}else if(y>=2&&d===best[y])ex[y].push(P.slice(-d-2));if(d===E.length){E.push(y);break;}let z=E[d];E[d]=y;y=Math.abs(z-y);}er++;}
return {N,best,ex,er,counts:cnt.map(x=>Array.from(x).slice(0,55))}}
const x=scan(200000000)
if(x.best.join()!=="36,35,14,11,9,2,0" ||
   x.counts[4][9]!==1 || x.counts[3][11]!==1 || x.counts[2][14]!==1)
  throw Error("census mismatch")
```

The [admissible-wheel height-three theorem](https://github.com/eliottcassidy2000/math/blob/961bb19c0fe2825b1c59a64fcb36b9fd3fdb0c2c/research/gauss-gilbreath-cap-six-height-three-all-cones-cutoff.md) reaches depth 51 uniformly. These actual-prime examples and bounded maxima do not establish binary cooling outside the scan or prove the prime-2 wall.
