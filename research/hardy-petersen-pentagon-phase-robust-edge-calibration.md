# Petersen and Heawood: robust edge calibration separates at one erasure

In the [Petersen–Heawood perimeter comparison](https://github.com/eliottcassidy2000/math/blob/ed8b33591407fb429bf2c09a7accaa7a80a1ebe0/research/heawood-petersen-integral-perimeter-lattices.md), a marked physical edge bank gives a primitive full row lattice exactly when it is spanning and connected. Disconnected banks lose a binary cut; every spanning tree suffices integrally. Apply this criterion *after deleting any subset of probes*. With trusted perimeter readings, an r-edge-erasure bank (uniform over all moduli) is exactly an (r+1)-edge-connected spanning subgraph. For one unknown corrupted reply the criterion is distance at least 3, equivalently robustness to two erasures. Necessity already holds over F2. The same reasoning applies to phases valued in Q/Z, since integral generation forces a common kernel element to vanish.

The finite comparison is:
 
| Bank | Heawood | Petersen |
|---|---:|---:|
| No error | 13 | 9 |
| One known erasure | 14 | 11 |
| One wrong reply, fixed | 21 | 15 |

The 10-edge lower bound for Petersen can only be attained by a spanning cycle, which does not exist (also checked by the finite replay). A spanning theta with eleven edges is the union of the following paths, using the two-subset bitmasks as vertex labels:
```
3--20--9
3--24--6--9
3--12--17--10--5--18--9
```
Both full graphs have edge connectivity 3, and any missing edge in a cubic bank creates a vertex of degree at most 2. The Heawood Hamilton cycle and probe comparison are in [the companion note](https://github.com/eliottcassidy2000/math/blob/c3d9dd1c6c7c1713468f537c01aa00328af38cec/research/hardy-heawood-hexagon-phase-noisy-edge-calibration.md).

## Petersen binary adaptive cap: 14 versus Heawood's 19

For the *binary* problem, start with the 11-edge theta. Trusted pentagon parities span the binary cycle space, so subtract any particular solution; the residual is a cut. Its three path parities must agree, and a single wrong bit identifies the unique disagreeing path. If there is no disagreement, all initial bits are correct. Otherwise the error is spent and any remaining physical edge gives a noiseless binary test. The replay checks that three additional reads suffice for the worst initial path and are necessary among minimum-size spanning bridgeless initial banks. Each of the 60 eligible initial banks has a six-candidate class, which no two binary tests can separate. This claims neither global adaptive optimality nor the analogous adaptive budget for a full phase at all moduli.

## Replay
```js
const V=[];
for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)V.push((1<<i)|(1<<j));
const E=[];
for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)if(!(V[i]&V[j]))E.push([i,j]);
const cuts=Array.from({length:512},(_,s)=>E.reduce((m,[i,j],e)=>
  m|((((s>>i)^(s>>j))&1)<<e),0));
function pc(x){let k=0;for(;x;x&=x-1)k++;return k}
let min=Infinity,n=0,hist={};
for(let B=0;B<32768;B++){
  const size=pc(B);
  if(size>11||cuts.slice(1).some(c=>pc(c&B)<2))continue;
  min=Math.min(min,size);n++;
  let seen=0,d=0;
  for(let i=0;i<15;i++)if((B>>i&1)&&!(seen>>i&1)){
    const X=[0]; seen|=1<<i;
    for(let j=i+1;j<15;j++)if(B>>j&1){
      const c=cuts.find(c=>(c&B)===((1<<i)|(1<<j)));
      if(c!==undefined){seen|=1<<j;X.push(c);}
    }
    function D(A){
      if(A.length<=1)return 0;
      let y=Infinity;
      for(let e=0;e<15;e++)if(!(B>>e&1)){
        const U=A.filter(a=>a>>e&1),W=A.filter(a=>!(a>>e&1));
        if(U.length&&W.length)y=Math.min(y,1+Math.max(D(U),D(W)));
      }
      return y;
    }
    d=Math.max(d,D(X));
  }
  hist[d]=(hist[d]||0)+1;
}
console.log(Math.min(...cuts.slice(1).map(pc)),min,n,hist); // 3,11,60,{3:60}
```

This separates the finite observation geometries by the first redundancy threshold: the odd Moore example needs a theta while the handle has a spanning circuit. The difference is independent of the deterministic prime-pair cancellation estimate.
