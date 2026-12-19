# Width-29 Rule 30: the 1/6 gap ceiling and the finite allowance are both sharp

The [upper bound](https://github.com/eliottcassidy2000/math/blob/22fd6362360081d741b452f9170cd7520f71c247/research/rule30-width29-one-sixth-gap-ceiling.md) for arbitrary starts and free exterior under center alternation is 6K−m≤35. The archived cut spotted by Gauss removes the displayed 30-gap equality candidate, but a different **12-gap** word really lifts. Thus the asymptotic limiting fraction **1/6** is exact for this strip model. The constant **35** is also exact, from a separate seven-gap witness.

## Two explicit lifts

Use the same encoding as the strip certificates: least significant bit is the observed left site, and center inputs on each pair of ticks are 0 then 1. Each exterior string below supplies one bit per tick, in order.

* Periodic word `134141113411` has 2 gaps of size three out of 12 and duration 37 sampled intervals. Start at state `214032345` and apply exterior string `00000000001001000000000101100001000100000000000000000000000000000000000000`. The full 29-bit state returns to its initial value exactly, so the exterior and state pattern can be repeated indefinitely.
* Finite tape `10001000100010001000100010001` gives seven successive size-three gaps. Start at `1647155` and use exterior string `0000000000000001100010010001000100000100000000000000000000`. This attains 6·7−7=35. No claim is made that the finite extremizer extends to a periodic trajectory with that gap density.

Exact direct replay (no subset graph or search needed):
```js
const F=(s,c,e)=>(((s<<1)|c)^(s|((s>>>1)|(e?2**28:0))))&(2**29-1);
function replay(s,T,E){
 if(E.length!==2*T.length)throw Error("wrong exterior length");
 for(let j=0;j<T.length;j++){
  if((s&1)!==+T[j])throw Error("site "+j);
  s=F(F(s,0,+E[2*j]),1,+E[2*j+1]);
 }
 return s;
}
const word="134141113411", T=[...word].map(g=>"1"+"0".repeat(+g)).join("");
if(T.length!==37||replay(214032345,T,"00000000001001000000000101100001000100000000000000000000000000000000000000")!==214032345)throw Error("return");
replay(1647155,"10001000100010001000100010001","0000000000000001100010010001000100000100000000000000000000");
```

The periodic witness was found after intersecting the [older width-26 factors](https://github.com/eliottcassidy2000/math/blob/d2429c58ef1388a0fab5156b448392b8c4d8fb32/research/rule30-width26-time-upper-twenty-four-over-109.md) as suggested, then lifting the remaining maximizing word. Exact phase banks stabilized after 111 and 148 samples at the same 13,654 states. The finite witness was recovered by left-permutive backwards reconstruction and then tested forward. These are certificates in a free-exterior strip only: neither supplies the exterior of the actual singleton orbit, so no Rule 30 prize is resolved.
