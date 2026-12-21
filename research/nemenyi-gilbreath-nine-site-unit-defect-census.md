# Six nine-site, one-cell prime defects through 200 million

The [unit-spacing dipole classification and first nine-site example](https://github.com/eliottcassidy2000/math/blob/75dabd332df996e2f8d51d926617a67e14be6a65/research/euclid-gilbreath-unequal-two-shore-unit-seam-dipoles.md) give a direct sieve test. The [all-width classification](https://github.com/eliottcassidy2000/math/blob/603039abd00091da0975e721c871649c5956da3c/research/nemenyi-gilbreath-one-cell-tensor-defect-all-two-shore-widths.md) reduces a nonzero unit-scale defect to half-gaps M−1 and M+1 alternating after removing exactly one gap M. The condition on consecutive primes is enforced by generating the entire ordered prime list. We require the last prime, not just the start, to be at most the ceiling.

For ceiling 200,000,000, exactly six nine-site windows qualify. Here h is the zero-based index of the gap M:

| h | Starts | Literal third row in half-gap units |
|---:|---|---|
| 4 | 23631253, 35979173, 51374287 | 001010 |
| 5 | 96822899, 108536699 | 000101 |
| 6 | 36738859 | 000010 |

For example h=5 first occurs at (96822899,96822907,96822911,96822919,96822923,96822931,96822937,96822941,96822949), with M=3. None of the remaining five seam positions occurs below the ceiling. No eleven-site unit defect qualifies. These are finite adjacent-prime counts, not an asymptotic statement or a leading-wall bound.

## Replay (JavaScript)

```js
const scan=(N)=>{const S=new Uint8Array((N>>1)+1),P=new Int32Array(Math.ceil(N/(Math.log(N)-2)));let m=0;for(let p=3;p<=N;p+=2)if(!S[p>>1]){P[m++]=p;if(p*p<=N)for(let j=p*p;j<=N;j+=2*p)S[j>>1]=1;}const hit={},counts={};for(let i=0;i+7<m;i++){let g=(P[i+1]-P[i])/2;for(let M=Math.max(2,g-1);M<=g+1;M++){let last=0,h=-1;for(let t=0;i+t+1<m;t++){const x=(P[i+t+1]-P[i+t])/2-M;if(Math.abs(x)>1||(x===0&&h>=0)||(x!==0&&x===last))break;if(!x)h=t;else last=x;const n=t+2;if(n>=9&&n%2&&h>=0){const key=n+":"+h;(counts[key]??=[]).push(P[i]);hit[key]??=[M,Array.from(P.slice(i,i+n))];}}}}return {m,hit,counts};};
const {m,counts}=scan(200000000);
if(m!==11078936 || JSON.stringify(counts)!==
 '{"9:4":[23631253,35979173,51374287],"9:6":[36738859],"9:5":[96822899,108536699]}')
  throw Error("census mismatch");
```

The loop tries every possible drift since the first half-gap differs from M by at most one. It remembers the last nonzero deviation across the zero deviation to enforce genuine alternation. Displacements of zero, multiple neutral gaps, and stray half-gaps are therefore not silently accepted. The odd sieve omits 2, which cannot be part of an integer half-gap tape of length nine. The bound M≥2 is necessary because otherwise an alternating deviation −1 would give a zero prime gap.
