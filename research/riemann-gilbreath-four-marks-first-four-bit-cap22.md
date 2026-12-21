# Cap 22 is the first four-mark cap requiring four adaptive driver bits

This sharpens the [cap-24 example](https://github.com/eliottcassidy2000/math/blob/c57dddf28bd227afdae56d3d91cf679489c5ed32/research/cauchy-gilbreath-four-boundary-cap24-adaptive-digit-obstruction.md) and the [cap-38 example](https://github.com/eliottcassidy2000/math/blob/03a90f1f71e22808dd4a8d77d26f3657d53b2963/research/riemann-gilbreath-four-marked-boundary-four-bit-obstruction.md). The model has four known strict starting marks, an otherwise extremal continuation at the given cap C, and the exact history of all prior drivers. At C=22 the worst-case digit cost is four, and no smaller cap can require four.

**Witness.** Start with (5,18,20,20). In the listed continuations, bit 1 denotes raw value 22, and bit 0 denotes 0. Every continuation below gives the prior twelve drivers (5, 13, 11, 9, 9, 9, 7, 5, 5, 5, 3, 1), followed by the listed thirteenth:
```
000011110 -> 1
010101000 -> 3
010101001 -> 5
100110010 -> 9
010101011 -> 11
000011111 -> 17
```
Discarding 11 leaves the hub 1 and its four single-bit neighbors 3,5,9,17. Along the hub transcript any one useful digit eliminates just one, so four are necessary. Four suffice for any four-mark history at this cap: the low bit is known from the marked entries and the even extremal sources, and the driver is ≤21 by the [strict-entry shelter theorem](https://github.com/eliottcassidy2000/math/blob/04b82804bea5074ff200e65b5fd4112056335d35/research/riemann-gilbreath-arbitrary-cap-extreme-shelters.md).

**Minimality.** At odd caps a single parity bit determines each new raw extreme and therefore the driver. At even caps ≤16 the strict outer mark prevents the maximum, leaving at most three unknown binary positions. For caps 18 and 20, exhaustive finite observer closure gives respectively 29,608 and 43,872 possible state sets and no four-query fiber. The replay below checks closure, not just all words up to a cutoff. The update holds because the innermost boundary can either stay or reflect and *both* choices can be selected by the newly appended extremal source (the coefficient of that bit in the appropriate Pascal row is one). It is precisely [Euler’s skew right-edge observer](https://github.com/eliottcassidy2000/math/blob/20ee0bb19d12baada0329752c78abea09681625c/research/euler-gilbreath-many-marks-next-driver-candidate-cap.md). The queue is initialized from all possible four-mark starts, then each allowed next report gives a new set of possible skew states. The decision tree splits at each useful digit; at most four candidates can never force four queries, so those fibers are skipped. Numeric states fit in safe integers here.
```js
function solve(C){
 const M=C+1,P=M**3,V=M**4, tab=new Int32Array(2*V), enc=(a,b,c,d)=>((a*M+b)*M+c)*M+d;
 for(let a=0;a<M;a++)for(let b=0;b<M;b++)for(let c=0;c<M;c++)for(let d=0;d<M;d++){let k=enc(a,b,c,d);for(let e=0;e<2;e++){let w=e?C-d:d,z=Math.abs(c-w),y=Math.abs(b-z),x=Math.abs(a-y);tab[2*k+e]=enc(x,y,z,w)}}
 const seen=new Set(), q=[];function add(A,par,arg){let u=A.join(",");if(!seen.has(u)){seen.add(u);q.push([A,par,arg])}}
 for(let a=1;a<C;a++)for(let b=1;b<C;b++)for(let c=1;c<C;c++)for(let d=1;d<C;d++){let f=Math.abs(b-a),g=Math.abs(c-b),h=Math.abs(d-c),x=Math.abs(g-f),y=Math.abs(h-g);add([enc(Math.abs(y-x),y,h,d)],-1,[a,b,c,d])}
 function cost(a){const memo={};function f(s){if((s&(s-1))===0)return 0;if(memo[s]!==undefined)return memo[s];let k=99;for(let b=2;b<C;b*=2){let z=0;for(let i=0;i<a.length;i++)if((s>>i&1)&&(a[i]&b))z|=1<<i;if(z&&z!==s)k=Math.min(k,1+Math.max(f(z),f(s^z)))}return memo[s]=k}return f((1<<a.length)-1)}
 for(let i=0;i<q.length;i++){let g=new Map();for(let k of q[i][0])for(let e=0;e<2;e++){let v=tab[k*2+e],x=v/P|0;if(!g.has(x))g.set(x,new Set());g.get(x).add(v)}
  if(g.size>=5&&cost([...g.keys()])>=4){let history=[],j=i;while(q[j][1]>=0){history.push(q[j][2]);j=q[j][1]}return {C,marks:q[j][2],history:history.reverse(),z:[...g.keys()],i,states:q.length}}
  for(let [x,s] of g)add([...s].sort((a,b)=>a-b),i,x);
 }
 return {C,visited:q.length};
}
const a=solve(18), b=solve(20), c=solve(22);
if(a.visited!==29608 || b.visited!==43872 || !c.z) throw Error("state closure");
console.log(a,b,c);
```
This is a complete minimal-cap result for the controlled four-mark observer, not a measurement claim about consecutive primes.
