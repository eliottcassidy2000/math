# At the depth-64 step-five chord, each dyadic class has logarithmically many shortest double-square seeds

The [29-step compiler](https://github.com/eliottcassidy2000/math/blob/45ade99dae2a9f5a2da2eec0f0307edc88293a16/research/collatz-depth64-first-chord-sharp-29-square-rival-all-classes.md) has just one surviving shortest word, also found independently in the [Hadamard replay](https://github.com/eliottcassidy2000/math/blob/80d6358e21a90849dbb5fa4b370f1c5d8c789954/research/collatz-step-five-sharp-29-double-square-every-dyadic-class.md) and [the synchronized two-square search](https://github.com/eliottcassidy2000/math/blob/93c409f2e39521ed366aa21cda6332b558166274/research/collatz-depth64-step-five-sharp-29-square-rival-every-class.md). Both square marks occur on infinitely many seeds in each dyadic class, but the seed count grows only logarithmically. Also, an additional square difference between the landing and any odd square rival is impossible, at arbitrary rival length.

## Exact asymptotic per class

Write ε=451+30√226, P=35831808. The norm equation for the winning arm is X²−226Y²=15185873998, X=32768q, Y=6561v, where q is the odd chord root and v² is the smaller square source. Center reduction by ε bounds |Y| by 123095; the only reduced positive elements are 783352±51459√226. The modular phases on each branch are:

| Sign of reduced Y | Exponent mod 16384 for v₂(X)=15 | Exponent mod 2187 for 6561 dividing Y | Joint exponent mod P |
|---|---:|---:|---:|
| positive | 15534 | 298 | 17382574 |
| negative | 850 | 1889 | 18449234 |

Each row lists the only permissible phase in its period for those readings. The chord root modulo 113 is automatic from the norm (reducing gives q≡±18). On the two progressions q(t) has valuation identity v₂(q(t+m)−q(t))=1+v₂(m), by the unit argument in the compiler. Hence it runs injectively through odd residues modulo 2^59 as t runs modulo 2^58. Every fixed corridor class n≡N mod 2^64 gives q²≡(113N+85)/32 mod 2^59. Since that value is 1 mod8, there are exactly four chord-root residues. Each gives one progression for t on each ray. The eight resulting progressions are disjoint as positive norm points and thus as seeds (positive X determines positive Y).

On each progression n grows as a positive constant times ε^(2j), with j advancing by P·2^58. Therefore the exact per-class leading count up to B is
```
#{n≤B in the given class with both squares at the shortest arm}
   = 4 log(B)/(35831808·2^58·log(451+30√226)) + O(1).
```
The result is about shortest 29-step certificates in each class. It does not bound the number of seeds admitting longer marked arms.

## The additional square difference dies before any Pell search

Every corridor seed has n≡251 mod256; at step five y=(81n+85)/32 is therefore 6 mod 8. If z is any odd square rival, then z≡1 mod8. Consequently y−z≡5, y+z≡7 and n−z≡2 mod8, all nonsquares. This veto does not need the shortest word or a shared Pell phase. The word at length 29 gives an odd square rival, so in particular the third mark y−z is impossible on both rays. This statement does not rule out the square difference with an **even** square rival arriving by a longer arm.

## Phase replay

```js
const mod=(x,m)=>(x%m+m)%m;
const D=226n,N=15185873998n,a=451n,b=30n,H=123095;
let reps=[];
for(let y=-H;y<=H;y++){
 let t=Number(N)+Number(D)*y*y,x=Math.floor(Math.sqrt(t));
 if(BigInt(x)**2n-D*BigInt(y)**2n===N)reps.push([BigInt(x),BigInt(y)]);
}
if(reps.map(v=>v.join()).join(";")!=="783352,-51459;783352,51459")throw Error("norm reps");
function clock(x,y,m,pass){
 let X=mod(x,m),Y=mod(y,m),u=X,v=Y,k=0,h=[];
 do{
  if(pass(u,v))h.push(k);
  [u,v]=[mod(a*u+D*b*v,m),mod(b*u+a*v,m)];k++;
 }while(u!==X||v!==Y);
 return [k,h];
}
for(let [x,y] of reps){
 let odd=clock(x,y,65536n,u=>u===32768n);
 let ternary=clock(x,y,6561n,(_,v)=>v===0n);
 let ex=y<0n?[[16384,[850]],[2187,[1889]]]:[[16384,[15534]],[2187,[298]]];
 if(JSON.stringify([odd,ternary])!==JSON.stringify(ex))throw Error("phase");
}
```

## Converting the alternative Pell representatives

The [independent extra-mark computation](https://github.com/eliottcassidy2000/math/blob/7faa85abfa39085b0d4e4ddd5df463faf7bf04aa/research/collatz-step-five-29-square-rival-four-rays-and-extra-mark-veto.md) lists four equivalent phase descriptions. In counting seeds, these are two distinct rays, not four: directly,
```
(783352−51459√226) ε = 4399732+292551√226,
(4399732−292551√226) ε = 783352+51459√226.
```
Thus exponent 18449233 on the positive 4399732 representative is exactly exponent 18449234 on the negative 783352 representative. Exponent 17382575 on the negative 4399732 representative is exactly exponent 17382574 on the positive 783352 representative. Shifting representatives preserves the extra-mark veto from that computation but must not double the logarithmic count here.

## Any finite continuation, on each of the 74,130 addresses

Fix any one corridor address modulo 2^64 and any H-bit parity continuation after shortcut 64. The usual parity-address bijection determines exactly one refinement modulo 2^(64+H): it follows recursively from the two inverse affine branches, since the odd branch multiplier 3 is a unit at 2. The refined chord equation modulo 2^(59+H) still has exactly four odd square roots, because the right side remains 1 mod 8. Each of the two Pell rays therefore gives four exponent progressions at this higher precision, and each progression has exponent period multiplied by 2^H. The count for any prescribed continuation is asymptotically exactly 2^(−H) times the count on the original address. This statement uses both lifts of the next dyadic seed bit: individual fixed chord-root progressions may fix one extra bit, but their union has all refinements.

In particular, on *every* original corridor class one can retain the step-five square chord and the sharp 29-step square rival, prescribe H more odd shortcuts after step 64, and then prescribe sufficiently many halvings to force a drop. For a large enough lift the first 64 steps stay above the start by hypothesis and the added odd shortcuts strictly increase. Every shortcut satisfies T(x)+1≤(3/2)(x+1); after the H odds, taking K halvings with 2^K>2(3/2)^(64+H) ensures a height below n. This gives unbounded **finite** first-drop times in each of the 74,130 individual classes while keeping both earlier marks. The added continuation is not promised to remain no-111; that restriction is only on the first 64 shortcuts.
