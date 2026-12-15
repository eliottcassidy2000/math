# Adding 11 splits the exceptional odd three-loss plateau class

The [105-wheel certificate](https://github.com/eliottcassidy2000/math/blob/e62f7ee4e17cd78ddd89875c70785cd41f97b4c1/research/gilbreath-three-loss-combined-105-wheel-single-residue.md) reduces spans below 191263221309169293748774 to H≡−2 mod 105. Retain all simultaneous residue positions after adjoining 11. There are 480 unit positions and ten unit refinements of that H class. Their exact minimum cycle costs are:

| H mod 1155 | H mod 11 | Minimum mean gap quotient | Potential range |
|--:|--:|--:|--:|
| 103 | 4 | 48/61 | 1217 |
| 208 | 10 | 1/1 | 9 |
| 313 | 5 | 2/1 | 20 |
| 523 | 6 | 36/37 | 629 |
| 628 | 1 | 47/52 | 719 |
| 733 | 7 | 32/29 | 794 |
| 838 | 2 | 39/43 | 711 |
| 943 | 8 | 104/103 | 2264 |
| 1048 | 3 | 131/157 | 2714 |
| 1153 | 9 | 1/2 | 1 |

Thus **below the same 105-wheel span fence, only H≡103 or 1153 mod 1155 survive**. The first of those drops out below **188127759009424639490648**, leaving H≡−2 mod 1155. In particular the least expensive nonalternating class is not a small perturbation of −2: its exact wheel cycle mean is 48/61, attained by a tight cycle on the 480-position wheel. These are necessary conditions only for the odd exactly-three-loss plateau, not assertions about other potential Gilbreath failures.

## Exact certificate

For fixed h an edge x→y has outgoing quotient cost t, the least nonnegative solution of y=x+2(1+ht) modulo 1155. Since h is a unit, it suffices to check 0≤t<1155. To prove a proposed minimum A/B, find a vertex potential d with d(y)≤d(x)+Bt−A. All closed walks then cost at least A/B per step, and a tight directed cycle proves sharpness. The short-edge relaxation below is only how the potential is generated: the verification still checks **every** edge, and searches for a cycle of tight short edges. In an actual plateau with L gaps, summing the potential inequality gives sum(t)≥ceil((A L−Δ)/B), where Δ is the range of the verified potential. Round H upward to the first integer in its class at or above the archived H lower bound. This yields the stated physical span by 2L+2H sum(t), using the same L and H premises as the 105-wheel certificate. Monotonicity extends the bound whenever the certified support has more than L gaps.

```js
const W=1155, U=Array.from({length:W},(_,x)=>x)
  .filter(x=>x%3&&x%5&&x%7&&x%11), S=new Set(U);
const rows=[[103,48,61,1217,"188127759009424639490648"],[208,1,1,9,"239079027157844877185156"],[313,2,1,20,"478158054458828129458400"],[523,36,37,629,"232617432035598749710888"],[628,47,52,719,"216090659420781372750040"],[733,32,29,794,"263811339819787845399112"],[838,39,43,711,"216839117319931615430654"],[943,104,103,2264,"241400182459661737623544"],[1048,131,157,2714,"199486321835515674311688"],[1153,1,2,1,"119539513509773465123400"]];
const L=345744867380n,H0=345744867421n;
for(const [h,A,B,Delta,span] of rows){
 const d=new Int32Array(W), step=(x,t)=>(x+2*(1+h*t))%W;
 for(let k=0;k<U.length;k++){
  let changed=false;
  for(const x of U)for(let t=0;t<=16;t++){
   const y=step(x,t);
   if(S.has(y)&&d[y]>d[x]+B*t-A){d[y]=d[x]+B*t-A;changed=true;}
  }
  if(!changed)break;
 }
 if(Math.max(...U.map(x=>d[x]))-Math.min(...U.map(x=>d[x]))!==Delta)
   throw Error("potential range "+h);
 for(const x of U)for(let t=0;t<W;t++){
  const y=step(x,t);
  if(S.has(y)&&d[y]>d[x]+B*t-A)throw Error("potential edge "+h);
 }
 const color=new Int8Array(W);
 function cycle(x){
  color[x]=1;
  for(let t=0;t<=16;t++){
   const y=step(x,t);
   if(!S.has(y)||d[y]!==d[x]+B*t-A)continue;
   if(color[y]===1||color[y]===0&&cycle(y))return true;
  }
  color[x]=2;return false;
 }
 if(!U.some(x=>!color[x]&&cycle(x)))throw Error("no tight cycle "+h);
 const H=H0+(BigInt(h)-H0%1155n+1155n)%1155n;
 const T=(BigInt(A)*L-BigInt(Delta)+BigInt(B)-1n)/BigInt(B);
 if(2n*L+2n*H*T!==BigInt(span))throw Error("physical span "+h);
}
```

The clock connection is the same reason a pair of delayed Fermat reads cannot be checked in separate unmarked coordinates: projecting the 105- and 11-wheel paths can forget whether they use the same paid edges. The common 1155 position retains that relation. None of the wheel cycles is claimed to occur on consecutive primes.
