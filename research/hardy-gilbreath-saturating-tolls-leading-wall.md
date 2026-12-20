# Saturating sibling tolls sharpen the leading-one staircase test

The [exact ancestral toll recurrence](https://github.com/eliottcassidy2000/math/blob/0ce9d5dcb2f2e2ef59b4deb8e63a9835d5b2f821/research/littlewood-gilbreath-leading-path-tolls-and-sharp-four-read-collar.md) says that the height at a cell is the greatest score of an ancestry path. Its score is its initial height minus the sum of its unused-parent values (sibling tolls). This turns the staircase picture into a first-crossing question: a path from a high orange input cannot threaten a leading value ≤1 after paying enough sibling tolls, regardless of how many other orange cells there are. The exact optimum can pick the larger parent at each step.

## A threshold-preserving cap

Suppose the question is only whether the target height exceeds T. For an edge e out of a parent, let H_e bound the greatest initial value among that parent's possible ancestors. Use the clipped sibling toll min(a_e,max(0,H_e−T)) instead of the true sibling value a_e. Then the computed maximum equals the true maximum **above T**, and is at most T exactly when the true maximum is at most T.

Indeed each path that ever uses a clipped edge already pays enough at that edge to have score ≤T, even before paying the later nonnegative tolls. Every other path retains its exact score. For a uniform initial cap H, it is therefore sufficient to keep tolls saturated at max(0,H−T). For T≥0 and integer H≥T+1 this uniform cap is sharp as a test for all tapes with that ceiling: the one-step tape [H,H−T] has exact apex T; clipping the second toll at anything smaller falsely lets the left path exceed T. The local cap can be tightened with any proven upper bound on score arriving at the parent, as long as that bound applies to the paths under the toll rule currently in use.

A different, deliberately coarse observer reads only min(a_e,2^b−1), i.e. the small integers exactly and “at least” for larger costs. It dominates reading a_e modulo 2^b at the same word width, pointwise, so it can only improve the leading upper bound. This is a different side information model: parity is available from Rule 90, whereas positivity and the clipped thresholds are not. Small clipping caps below H−T can still yield false alarms.

## Actual-prime comparison

Use the same top tape of odd-prime half-gaps minus one as [Weil's low-digit audit](https://github.com/eliottcassidy2000/math/blob/902f52dbb90ef62d8dcb5fac3721a2c85462e525/research/weil-gilbreath-leading-path-low-digit-frontier.md). The first absolute difference removes the harmless uniform shift; in the mixed odd/even triangle this tests the even input to the next leading-one step. The table compares the upper bounds at all 13,846 nonempty odd-prime gap prefixes ending at or below 150,000. A miss is upper bound >1, not a failure of Gilbreath.

| Lower toll read | First miss | Number of misses | Largest upper bound |
|---|---:|---:|---:|
| min(a,1), one bit | 317 | 13,620 | 19 |
| 2·1[a≥2], different one bit | 29 | 13,839 | 31 |
| min(a,3), two bits | 3,673 | 7,564 | 8 |
| min(a,7), three bits | 74,381 | 330 | 3 |

The three-bit saturated observer first misses later than the old four-low-digit rule (20,509) and has fewer misses (330 versus 868) in this range. At each listed first miss the exact normalized apex is 1 while the displayed test returns 2. There is no claim that clipped bits can be inferred from modular data, or that the remaining misses are bounded indefinitely.

The exact proof target exposed by the comparison is a lower bound on the total clipped toll **along paths from a sufficiently high input to the wall**. A global orange-cell count or one uniform area estimate does not supply this. [Euclid's orange-plus-parity certificate](https://github.com/eliottcassidy2000/math/blob/61e85a519604ab80c3f09232b8f71b0e83f1d24a/research/euclid-gilbreath-leading-wall-path-tolls-and-critical-orange-cell.md) is complementary: it reads thresholds of the real cells and isolates a common unpaid sibling. Neither result deduces these readouts from prime adjacency for all depths.

## Replay

```js

function primes(N){const S=new Uint8Array(N+1),p=[];
 for(let j=2;j*j<=N;j++)if(!S[j])for(let k=j*j;k<=N;k+=j)S[k]=1;
 for(let j=3;j<=N;j+=2)if(!S[j])p.push(j);
 return p;
}
function scan(N){
 const p=primes(N),g=Int32Array.from(p.slice(1),(x,i)=>(x-p[i])/2-1),
 B=[g.slice(),g.slice(),g.slice(),g.slice()],stats=B.map(()=>({first:null,fails:0,max:0}));
 for(let depth=0,l=g.length;l>0;l--,depth++){
  for(let k=0;k<B.length;k++){
   const a=B[k][0],s=stats[k];if(a>1){s.fails++;s.first??=[p[depth+1],a,g[0]];}s.max=Math.max(s.max,a);
  }
  for(let j=0;j<l-1;j++){
   const x=g[j],y=g[j+1],x1=x>0?1:0,y1=y>0?1:0,x2=x>1?2:0,y2=y>1?2:0;
   const x3=Math.min(x,3),y3=Math.min(y,3),x7=Math.min(x,7),y7=Math.min(y,7);
   B[0][j]=Math.max(B[0][j]-y1,B[0][j+1]-x1);
   B[1][j]=Math.max(B[1][j]-y2,B[1][j+1]-x2);
   B[2][j]=Math.max(B[2][j]-y3,B[2][j+1]-x3);
   B[3][j]=Math.max(B[3][j]-y7,B[3][j+1]-x7);
   g[j]=Math.abs(x-y);
  }
 }
 return {oddPrimes:p.length,last:p.at(-1),stats};
}

const r=scan(150000);
if(JSON.stringify(r)!==JSON.stringify({"oddPrimes":13847,"last":149993,"stats":[{"first":[317,2,1],"fails":13620,"max":19},{"first":[29,2,1],"fails":13839,"max":31},{"first":[3673,2,1],"fails":7564,"max":8},{"first":[74381,2,1],"fails":330,"max":3}]}))throw Error(JSON.stringify(r));
```


## First three-bit obstruction: exactly one one-unit repair

At endpoint 74,381 the normalized path bound is 2 and the actual apex is 1. A maximizing path from top column 3,730 has only one sibling toll exceeding 7: the cell at zero-based depth 1, column 3,729. The three consecutive primes 34,963, 34,981 and 35,023 give half-gaps 9 and 21, hence value 12 at that cell. Any one-cell repair must hit this maximizing path and must use a cell whose clip was not already exact, so this is the only candidate. Increasing that cell's lower toll to 8 makes the entire path upper bound 1. This is a named arithmetic input to a certificate, not evidence that every later obstruction has a one-cell repair.

```js

function primes(N){const S=new Uint8Array(N+1),p=[];
 for(let j=2;j*j<=N;j++)if(!S[j])for(let k=j*j;k<=N;k+=j)S[k]=1;
 for(let j=3;j<=N;j+=2)if(!S[j])p.push(j);
 return p;
}

function detail(P,C=7){
 const pp=primes(P), base=Int32Array.from(pp.slice(1),(x,i)=>(x-pp[i])/2-1),n=base.length,ix=(d,j)=>d*n-d*(d-1)/2+j;
 function go(repair,tr){const a=base.slice(),u=base.slice(),M=tr?new Uint8Array(n*(n+1)/2):null;
  for(let l=n,d=0;l>1;l--,d++)for(let j=0;j<l-1;j++){
   const x=a[j],y=a[j+1],lx=Math.min(C,x)+Number(repair===ix(d,j)&&x>C),ly=Math.min(C,y)+Number(repair===ix(d,j+1)&&y>C),f=u[j]-ly,g=u[j+1]-lx;
   if(M)M[ix(d+1,j)]=f>=g?((y>C)?2:0):1+((x>C)?2:0);
   u[j]=Math.max(f,g);a[j]=Math.abs(x-y);
  }
  return [u[0],a[0],M];
 }
 const [upper,exact,M]=go(-1,true),W=[];
 let j=0;for(let d=n-1;d>0;d--){const v=M[ix(d,j)],k=j+1-(v&1);if(v&2)W.push([d-1,k]);j+=v&1}
 return {P,n,upper,exact,src:j, candidates:W.map(([d,j])=>[d,j,go(ix(d,j),false)[0]])};
}

const r=detail(74381);
if(JSON.stringify(r)!==JSON.stringify({"P":74381,"n":7336,"upper":2,"exact":1,"src":3730,"candidates":[[1,3729,1]]}))throw Error(JSON.stringify(r));
```
