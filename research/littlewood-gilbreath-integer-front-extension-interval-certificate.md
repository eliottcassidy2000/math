# Two endpoints certify every periodic extension of a Gilbreath front train

For the [zero-corridor moving front model](./gilbreath-many-moving-fronts-dyadic-periods.md), suppose a named prefix is periodic with period p and every coordinate is bounded by an integer M. At a fixed phase, the next coordinate has period return F, a composition of 2p maps x↦|x−a| whose pivots are integers. This return maps [0,M] into itself. No enumeration of individual scalar trajectories is needed to find every possible periodic extension.

Start with I=[0,M] and repeatedly replace I by F(I). Each image is an integer interval, and the images are nested. To propagate one fold over [l,r], its new upper endpoint is max(|l−a|,|r−a|); its new lower endpoint is zero if a is inside the interval and otherwise min(|l−a|,|r−a|). This computes the exact image even if the fold crosses the interval. Stop at the first unchanged interval [L,R].

**Certificate.** The phase coordinate of a periodic extension can be chosen arbitrarily in [L,R] and nowhere else. F on this interval is the identity or the reflection x↦L+R−x, determined by one endpoint if L<R. For any original height in [0,M], the first common entry time into the periodic fiber is exactly the number of strict interval-shrink iterations. It is at most M−(R−L) returns.

Indeed the absolute folds are 1-Lipschitz and send integer intervals onto integer intervals by the adjacent-step property. On the stable interval, the map is onto; realizing the full diameter forces the two endpoints to map to the two endpoints, in either order, and saturation of the Lipschitz bound then determines every interior point. Any periodic extension must belong to all iterated images. The shrinking interval images are exact, so before stability some actual initial height is not yet periodic. This yields both the exact list of extension heights and a test for whether doubling is possible: a nontrivial stable interval reflected by F. A singleton cannot double.

## Replay of the period-32 branch

The period-32 witness (43,11,28,11,9,9,7,3) enters its cycle at phase (43,11,15,0,15,4,6,4). Fix that phase, and restrict all later initial heights to [0,43]. For each width 9 through 22, **there are exactly two phase-periodic extension choices per surviving prefix**, neither doubling. Hence there are exactly 16,384 periodic width-22 prefixes extending the named phase, all of least period 32. This is a certified barrier for that prefix, not a bound on other front trains.

```js
const MAX=43, f=x=>x.map((v,i)=>Math.abs(Math.abs(v-(x[i-1]??0))-Math.abs((x[i-1]??0)-(x[i-2]??0))));
function phases(x,p){
 let z=x,A=[]; for(let i=0;i<p;i++){A.push(z);z=f(z);}
 if(String(z)!==String(x))throw Error("phase");return A;
}
const step=([l,r],a)=>[l<=a&&a<=r?0:Math.min(Math.abs(l-a),Math.abs(r-a)),Math.max(Math.abs(l-a),Math.abs(r-a))];
let L=[[43,11,15,0,15,4,6,4]];
for(let n=9;n<=22;n++){
 const B=[];
 for(const x of L){
  const A=phases(x,32),piv=A.flatMap(z=>[z.at(-1),Math.abs(z.at(-1)-z.at(-2))]);
  const F=I=>piv.reduce(step,I);
  let I=[0,MAX], J=F(I);
  while(String(I)!==String(J)){I=J;J=F(I);}
  const [a,b]=I;
  if(b-a!==1||F([a,a])[0]!==a)throw Error("unexpected fiber");
  B.push([...x,a],[...x,b]);
 }
 if(B.length!==2**(n-8))throw Error("count");L=B;
}
console.log(L.length);
```
