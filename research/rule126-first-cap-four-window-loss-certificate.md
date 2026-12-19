# Four named windows explain almost all of the remaining Rule 126 endpoint loss

[Euler's window-loss dual](https://github.com/eliottcassidy2000/math/blob/79c3738058f797cd55a995a5a7b113f00389f426/research/euler-stationary-transport-window-loss-dual.md) turns the first-cap stationary deficit on each side of the tight gap into a certificate with overlap charged only once. Four specific windows already explain **at least 99.29% of the left-side loss and 99.89% of the right-side loss**. Here “loss” is measured against available common mass on the component, excluding the mandatory tight gap itself. These are percentages of the loss, not of total triples.

## The windows

Start the true b₀-windows at the following coordinates (numerators over 65,536):

| Component | Window starts | Certified loss as fraction of all triples |
|---|---|---:|
| Left | 24,171 | 0.0303765130… |
| Right | 31,947; 40,539; 49,131 | 0.0542088971… |

The three right windows overlap. Their demand sums alone are not a valid certificate: the repeated common capacity must be removed. The left uses only one window. These fractions need not be their exact optimum; the small unexplained part may come from additional windows or from the conservative grid mass estimates.

## Exact certification without knowing b₀ exactly

For every chosen true window use an **inner** dyadic interval of length l/N to bound its common mass from below, and a spanned **outer** interval of length h/N to bound the admissible stationary slack from above, where l=floor(N b_L), h=ceil(N b_U), and [b_L,b_U] is [the 38-bit bracket](https://github.com/eliottcassidy2000/math/blob/1b9b37d5130f8b5f07dc5fe8fa4708f520992f5e/research/rule126-first-cap-tight-window-localization.md). In the union of those inner intervals count only common mass on homogeneous bins wholly inside the **certified allowed component**. Thus the computed common union mass is no greater than the actual one. The sum of the upper slacks bounds the total reserve available in those windows. Subtract this sum from the lower bound on their common union mass. This yields the same overlap-corrected inequality even though some inner windows overlap and even if the actual tight start is not unique.

The 65,536-bin replay gives the exact unnormalized losses

    left:      81392324 + 19762788 sqrt(17)
    right:    145263604 + 35264700 sqrt(17)
    total mass scale: 2680959236 + 650228124 sqrt(17).

For the denominator in the explained-loss fraction, subtract the [certified lower stationary component value](https://github.com/eliottcassidy2000/math/blob/69c958157d9588d0e01fe2977d3d88466acb689e/research/rule126-first-cap-left-right-stationary-certified-shares.md) from the certified upper available common mass, on the corresponding side. This gives an upper bound for actual loss, so the coverage claims are conservative. All comparisons below are exact in Q(sqrt(17)).

## Replay

Use the [Perron setup](https://github.com/eliottcassidy2000/math/blob/8db407e0181bb320db801e5160e7ad45837aa19a/research/rule126-bottleneck-column-transport-certified-limit.md) up to, but not including, the line beginning `let U=[cross]`. Append:

~~~js

const add=([a,b],[c,d])=>[a+c,b+d],sub=([a,b],[c,d])=>[a-c,b-d], zero=[0n,0n];
const ns=2**38, lb=38356607939,ub=38356607940,leftBound=117958950365,rightBound=117958950368;
function signType(state,b){
 if(state===""&&b===1)return "1";
 if(state==="1"&&b===1)return "1";
 if(state===""&&b===0)return "+";
 if(state==="+"||state==="-")return state;
 const p=state+b;return p.length<4?p:p==="1011"?"+":"-";
}
function run(k){
 const N=2**k, u=2**(38-k), l=Math.floor(lb/u),h=Math.ceil(ub/u);
 const A=[],B=[],cert=[];
 function go(x,y,phase,n){if(!n){A.push(sum(x));B.push(sum(y));cert.push(phase==="+"||phase==="-");return;}
  for(let i=0;i<2;i++)go(T(x,i),T(y,i),signType(phase,i),n-1);
 }
 go(cross,panel,"",k);
 const a=[zero],b=[zero];
 for(let i=0;i<N;i++){a.push(add(a[i],A[i]));b.push(add(b[i],B[i]));}
 const m=A.map((x,i)=>sign(sub(x,B[i]))<=0?x:B[i]);
 const U=[m.map((x,i)=>i*u<rightBound?x:zero),m.map((x,i)=>(i+1)*u>leftBound+lb?x:zero)];
 const K=[m.map((x,i)=>(i+1)*u<=leftBound&&cert[i]?x:zero),m.map((x,i)=>i*u>=rightBound+ub&&cert[i]?x:zero)];

 const recipes=[[24171],[31947,40539,49131]];
 return recipes.map((recipe,side)=>{
  const chosen=new Uint8Array(N);let slack=zero;
  for(const i of recipe){
   const lo=Math.min(N,i+l),hi=Math.min(N,i+h);
   for(let t=i;t<lo;t++)chosen[t]=1;
   slack=add(slack,sub(b[hi],a[i]));
  }
  const gain=K[side].reduce((s,x,i)=>chosen[i]?add(s,x):s,zero);
  return [sub(gain,slack),a[N]];
 });
}
const options=run(16);
const rat=([a,b])=>q(BigInt(a),BigInt(b));
const cap=[["52415148","12711556"],["52422720","12717096"],["106766456","25894968"],["106779388","25900684"],["211354468","51260988"]], mass=[["7397468616","1793150880"],["7401969608","1795258520"],["15336608592","3719597240"],["15337151520","3719838400"],["34007052196","8247921660"]];
for(let i=0;i<2;i++){
 const lim=minus(div(rat(cap[2*i+1]),rat(cap[4])),div(rat(mass[2*i]),rat(mass[4])));
 const actual=div(rat(options[i][0]),rat(options[i][1]));
 if(sign(minus(actual,mul(lim,q(i===0?9929n:9989n,0n,10000n))))<0)
  throw Error("window coverage ratio");
}
if(JSON.stringify(options.map(([a,b])=>[a.map(String),b.map(String)]))!==
 JSON.stringify([[["81392324","19762788"],["2680959236","650228124"]],[["145263604","35264700"],["2680959236","650228124"]]]))
 throw Error("window table");

~~~

This is the fixed public Rule 126 continuum transport problem. It concerns neither the Rule 30 prizes nor the occurrence of arbitrary prime patterns.
