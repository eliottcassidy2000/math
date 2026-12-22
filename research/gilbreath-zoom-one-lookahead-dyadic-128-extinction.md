# One-symbol lookahead still loses at the dyadic zoom B=128

At raw cap 2B−2 and alphabet {0,...,B}, permit every raw pair (a,b), not only distance-B pairs. Gauss's exact one-symbol-lookahead census splits through B=64 (winning at B=4,16,64; losing at B=8,32). The next odd-exponent rung, B=128, is also losing. The last nonempty set is at round 14: 44 raw pairs with 128 pending-symbol entries in total. Round 15 is empty. This is a finite online result; it is not an all-rung parity theorem or an offline obstruction.

In the [absolute-difference lift model](https://github.com/eliottcassidy2000/math/blob/34d812f1d720b093db24d15a6b3bc3420d94bb5d/research/euclid-gilbreath-nonbinary-zoom-sharp-raw-cap.md), from (a,b) read a pending symbol q and then append (c,d) with both new second differences q. Let W_(a,b) be the finite-horizon set of pending symbols. The exact decreasing map keeps q if the union of W over legal successors at q is the whole alphabet, allowing a different successor for each revealed next symbol. Starting from all bits set, each application adds one full-pair seam to the guarantee. The convention concerns an ongoing stream and does not restrict the final half-pair.

The table at B=128 records (total pending entries, number of nonempty raw pairs), without deleting reflected pairs:
```text
 1   7560358 65025
 2   6076035 65025
 3   4274493 65025
 4   3311231 65025
 5   2896389 65025
 6   1901516 64069
 7    602085 55863
 8    129367 32353
 9    102173 32139
10     82523 32131
11     82345 32131
12     81585 31813
13     54412 24660
14       128    44
15         0     0
```

Exact JavaScript replay (the scratch successor list needs 16 slots, not 8, before any deduplication):
```js
function solve(B) {
  const n=2*B-1, N=n*n, M=1+(B>>>5);
  const F=new Uint32Array(M).fill(0xffffffff);
  F[M-1]=0xffffffff >>> (31-(B&31));
  let S=new Uint32Array(N*M), T=new Uint32Array(N*M);
  let full=new Uint8Array(N).fill(1), nextFull=new Uint8Array(N);
  const offsets=new Int32Array(16), rows=[];
  for(let s=0;s<N;s++) S.set(F,s*M);
  let previous=N*(B+1);
  while(true) {
    T.fill(0); nextFull.fill(0);
    let total=0,pairs=0;
    for(let s=0;s<N;s++) {
      const b=s%n, u=Math.abs((s/n|0)-b), base=s*M;
      let count=0;
      for(let q=B;q>=0;q--) if((S[base+(q>>>5)]>>>(q&31))&1) {
        let l=0, all=false;
        outer: for(let zi=0;zi<2;zi++) {
          const z=zi?u-q:u+q;if(z<0)continue;
          for(let ci=0;ci<2;ci++) {
            const c=ci?b-z:b+z;if(c<0||c>=n)continue;
            for(let wi=0;wi<2;wi++) {
              const w=wi?z-q:z+q;if(w<0)continue;
              for(let di=0;di<2;di++) {
                const d=di?c-w:c+w;if(d<0||d>=n)continue;
                const t=c*n+d;if(full[t]){all=true;break outer;}
                offsets[l++]=t*M;
              }
            }
          }
        }
        if(!all&&l) {
          all=true;
          for(let j=0;j<M;j++){
            let v=0;for(let i=0;i<l;i++)v|=S[offsets[i]+j];
            if((v>>>0)!==F[j]){all=false;break;}
          }
        }
        if(all){T[base+(q>>>5)]|=1<<(q&31);count++;}
      }
      total+=count;if(count)pairs++;if(count===B+1)nextFull[s]=1;
    }
    rows.push([total,pairs]);
    if(total===previous||total===0)return rows;
    previous=total;[S,T]=[T,S];[full,nextFull]=[nextFull,full];
  }
}
const rows=solve(128);
if(rows.length!==15||rows[13].join()!=="128,44"||rows[14].join()!=="0,0")throw Error("replay");
```
The replay also reproduces the known 464 nonempty pairs at B=16 and 8000 at B=64. The monotone iteration starts from the full pending table, so extinction excludes every starting pair, including all variable-distance strategies.

## Next even exponent: B=256 wins

The same exact replay stabilizes at B=256 after round 11 (round 12 confirms the fixed point). It leaves 130,304 nonempty ordered raw pairs and 333,454 pending-symbol entries, and the union of final pending masks contains all 257 symbols. Thus a starting pair can be chosen after seeing the first pending symbol, and a one-symbol-lookahead strategy exists at this rung. This is another finite positive example, not a proof of the observed odd/even exponent pattern.

```text
1   60534430   261121
2   48727063   261121
3   34289451   261121
4   26669654   261121
5   23408036   261121
6   15254123   260893
7   4616162   257868
8   685260   235546
9   524178   207874
10   414094   146940
11   333454   130304
12   333454   130304
```

To verify coverage with the displayed solver, replace its return line by
```js
if(total===previous||total===0) {
  const cover=Array.from(F,(mask,i)=>{
    let a=0; for(let q=0;q<N;q++) a|=T[q*M+i];
    return (a>>>0)===mask;
  }).every(Boolean);
  return {rows,cover};
}
```
