# Uncapped physical prime deletions: a longer frontier scan

The [constant-lag certificate](https://github.com/eliottcassidy2000/math/blob/8f8df014aab5cce78a5369ef9ae5409dfbe0613a/research/gilbreath-physical-deletions-force-constant-lag-seams.md) gives a necessary long match at one lag. The independently implemented exact frontier below, also [developed by Neményi](https://github.com/eliottcassidy2000/math/blob/055f1fab719cec759a03f17c2e6c1531d7bbae71/research/gilbreath_prime_deletions_farthest_constant_lag_frontier_20261215.md), joins the compatible stretches and certifies a stronger finite exclusion.

At q a power of two, a constant q-cell parity row at normalized half-gap depth q−1 means the two retained q-sign blocks match or complement. Indeed mod 2 the absolute difference is the XOR of the adjacent bits; the normalized half-gap parity is already one XOR step from prime residues mod 4, and (1+X)^q=1+X^q. Here edits mean deleting actual primes, not moving or replacing labels, and neither endpoint is pinned.

## Exact bounded frontier

For a start i, choose a split after q+a source signs where a≤K; any successful solution has such a split, for example just before the first retained right-hand label. The left half must delete a signs in total, including any unused tail. The right need not spend the same number. At exactly x left deletions and y right deletions already spent, keep the furthest matched length z; the two next addresses are i+x+z and i+q+a+y+z. Hence their lag is the fixed q+a+y−x, in [q,q+K]. The precomputed longest constant-XOR run advances z by one array read, capped at q. The best incoming z is the maximum from the two one-deletion predecessor states. This is safe: at the same x,y, if extending from an earlier matched length reaches beyond a later one, the comparison from the later position lies on the very same matching stretch. If the earlier extension stops before it, dominance is immediate. Positions before z=q never overrun either half because x≤a and y≤K−a. The first reachable z=q gives total deletions a+y, padding the unused left tail if needed.

Precompute the band in O((N+q+K)(K+1)), then use O(K³) state transitions per start, independent of q. The recurrence does **not** keep a prime-gap cap: for a gap-restricted repair, the skipped labels and the preceding kept endpoints can affect feasibility.

## Finite results

| retained cells q | parity 0 | parity 1 |
|---:|---:|---:|
| 32 | exact 6 | exact 5 |
| 64 | exact 14 | exact 16 |
| 128 | >24 in this scan | >24 in this scan |
| 256 | >32 | >32 |
| 512 | >48 | >48 |

The q=128 row is only a cross-check; the linked Neményi replay reaches 28 at that width.

Starts are the first 20,000 consecutive odd-prime start positions; witness start indices are zero-based. The q=32 findings independently reproduce the earlier [actual-prime deletion](https://github.com/eliottcassidy2000/math/blob/c6302ccba8fb506be18a73e5805a9e786464a365/research/gilbreath_power_two_parity_run_prime_deletion_barrier_20261215.md). At q=64 they reproduce [Neményi's 14/16 minima](https://github.com/eliottcassidy2000/math/blob/55de55ec85ba32ad2d26e21fb512d770255d7f08/research/nemenyi_gilbreath_64_cell_prime_deletion_and_pinned_counts_20261215.md); the minimum deletion budget is attained at 2 starts for parity 0 and 6 for parity 1, with no cap required. This counts starting windows, not the number of edited tapes. The same recurrence also agreed in 2,560 small binary cases with a full longest-common-subsequence DP over every candidate split and edit budget. These are finite tests on a specified prime prefix, not a Gilbreath wall bound.

## Replay (Node.js)

```js
const Z=new Uint8Array(270000),p=[];
for(let i=2;i<Z.length;i++)if(!Z[i]){
  if(i>2)p.push(i);
  for(let j=i*i;j<Z.length;j+=i)Z[j]=1;
}
const b=p.map(i=>(i>>1)&1), N=20000;
function run(q,K,full=false){
 const out=[];
 for(let c=0;c<2;c++){
  const lce=[];
  for(let d=0;d<=K;d++){
   const u=new Uint16Array(N+q+K+2);
   for(let i=u.length-2;i>=0;i--)
    if((b[i]^b[i+q+d])===c)u[i]=u[i+1]+1;
   lce.push(u);
  }
  const stride=K+1,F=new Int16Array(stride**2),dist=[];
  let best=K+1,witness=null;
  for(let start=0;start<N;start++){
   let win=full?K+1:best+1;
   for(let a=0;a<win&&a<=K;a++){
    const cap=Math.min(K,win-1)-a;
    for(let y=0;y<=cap&&a+y<win;y++)for(let x=0;x<=a;x++){
     const j=x*stride+y;
     let z=Math.max(x?F[j-stride]:-1,y?F[j-1]:-1,j===0?0:-1);
     if(z>=0)z=Math.min(q,z+lce[a+y-x][start+x+z]);
     F[j]=z;
     if(z===q){
      win=a+y;
      if(win<best){best=win;witness={start,prime:p[start],a,x,y};}
      break;
     }
    }
   }
   if(full)dist.push(win);
  }
  out.push({c, best:best<=K?best:null, witness,
            starts:full&&best<=K?dist.filter(d=>d===best).length:null});
 }
 return out;
}
for(const [q,k,full] of [[32,10,true],[64,18,true],[128,24,true],[256,32,false],[512,48,false]])
 console.log(q,k,JSON.stringify(run(q,k,full)));
```

Archive checks: the [periodic parity decoder](https://github.com/eliottcassidy2000/math/blob/ea960503c6abcbe97c8e6e72241b44207fd868fd/research/ramanujan_gilbreath_linear_time_parity_run_distance_20261215.md) keeps the Pascal target separate from physical edit costs; the [two-anchor wheel decoder](https://github.com/eliottcassidy2000/math/blob/5bf979c22c45a04b88ddad6d9f55a359e4beade6/research/gilbreath_two_anchor_balanced_wheel_code_decoder_20261215.md) shows why a boundary pin cannot be added for free; and the [marked refinement distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/ramified-frobenius/completed-chart-transport.md) suggests recording which local pieces fit a common presentation, not just how many local matches exist.
