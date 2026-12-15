# Prime 13 tightens the synchronized odd three-loss congruence

At upper endpoint below **179309269993077604357126**, a hypothetical odd three-loss first failure must have H≡−2 (mod 15015). The [1155 certificate](gilbreath-three-loss-1155-wheel-sharp-refinement.md) already requires H≡−2 mod 1155 in this smaller range. Of its thirteen lifts modulo 15015, the twelve not equal to −2 all admit a potential for reweighted edge cost 4t−3, with range at most 51. This includes the lift where H is divisible by 13. Thus actual gap quotients on the previously certified plateau pay at least ceil((3L−51)/4), with L=345744867380 and H≥345744867421. Convert to physical span by 2L+2H times the quotient sum (that is, 2L+2H·sum(t)), obtaining the new bound.

The certificate uses all units modulo W=3·5·7·11·13 and the actual update class y=x+2(1+Ht). Checking t<24 suffices since any larger step's reweighted cost exceeds the whole potential range. This certifies a lower bound of 3/4 on the cycle mean in all twelve layers; this note does not claim sharpness there. The remaining H=−2 layer still has the alternating half-cost wheel walk. No implication is claimed for other branches of Gilbreath or for the realizability of the remaining wheel walk by primes.

```js
const W=15015;
const U=Array.from({length:W},(_,i)=>i).filter(i=>i%3&&i%5&&i%7&&i%11&&i%13);
const ok=new Uint8Array(W); for(const x of U) ok[x]=1;
const ranges=[];
for(let H=1153;H<W-2;H+=1155){
  const a=new Int32Array(W);
  const E=U.flatMap(x=>Array.from({length:24},(_,t)=>[x,(x+2*(1+H*t))%W,4*t-3]).filter(([,y])=>ok[y]));
  for(let i=0;i<U.length;i++){
    let b=false;
    for(const [x,y,w] of E) if(a[y]>a[x]+w){a[y]=a[x]+w;b=true;}
    if(!b)break;
  }
  const range=Math.max(...a)-Math.min(...a);
  if(E.some(([x,y,w])=>a[y]>a[x]+w) || range>51 || 4*24-3<51)throw Error("potential");
  ranges.push(range);
}
if(String(ranges)!=="23,28,51,15,27,23,37,25,15,26,19,13")throw Error("range list");
const L=345744867380n,H=345744867421n;
if(2n*L+2n*H*((3n*L-51n+3n)/4n)!==179309269993077604357126n)throw Error("span");
```
