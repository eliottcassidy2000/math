# Span-only Gilbreath: retain named phase through the old edge

This compares two difficult endpoints from the [eight-gap shared span panel](https://github.com/eliottcassidy2000/math/blob/3cab4f2bbae1d2435e204d6427bec0353951cd27/research/gilbreath-eight-gap-single-span-simplex-three-prime-wheel.md) and the [three-gap span comparison](https://github.com/eliottcassidy2000/math/blob/a241a000e918b0e67c21a39ab70c14e59e5434a3/research/weil-gilbreath-three-gap-exact-span-and-two-guard-frontier.md). The hypothetical positive integral half-gaps need only satisfy their common total bound S. No future individual half-gaps or wheel guards enter these two comparisons.

| Old endpoint | Appends | S | Previous span certificate | Keep phase, enlarged box | Keep phase, simplex hull |
| --- | ---: | ---: | ---: | ---: | ---: |
| 9,739,339 | 8 | 182 | 863 | 453 | **449** |
| 20,831,299 | 3 | 129 | 236 (exact folds) | 294 | **294** |

Here “width” is the number of old-edge entries the indicated algorithm uses to force the whole incoming strip binary, not an information-theoretic minimum or a bound for every endpoint.

For each incoming parity vector e, positivity gives minima a_j=2−e_j. Intersecting the budget with this phase replaces the cap S−k+1 by the sharp separate upper bounds a_j+2 floor((S−sum a)/2). Infeasible phases are dropped; the enlarged-box comparator can also drop these phases, and otherwise uses S−k+1 rounded down to the lane parity. The hull forgets the joint budget after initialization, but never forgets the common phase. Scan one old-edge cell at a time. For inputs [a,A] and [b,B], the upper bound is max(A−b,B−a); the lower bound is max(0,a−B,b−A), rounded up to the XOR parity. Save the old lane before advancing to its neighbor. This encloses the true joint output inductively without pretending that distinct intervals describe independent values. Once the old tail and all incoming lanes are binary, every remaining sweep and terminal difference is binary. The prime-list prefix has an independently checked binary old tail: verify its depth-200 edge is binary at every append, then propagate binarity beyond that by induction. Store those deeper entries as packed parities.

At the eight-gap site, the main savings come from keeping phase, not from tightening the initial hull. At the three-gap site, exact folds outperform both interval variants. The earlier 325 matching bound at that site was withdrawn; neither interval calculation here uses that argument. This is a finite certificate, not an infinite replenishment result.

## Standalone JavaScript replay

```js
const result=(()=>{
const N=23000000,H=200,W=1024, sv=new Uint8Array(N+1),ps=[];
for(let i=2;i*i<=N;i++)if(!sv[i])for(let j=i*i;j<=N;j+=i)sv[j]=1;
for(let i=3;i<=N;i+=2)if(!sv[i])ps.push(i);
const E=new Uint32Array(H+1),A=new Uint32Array(W/32);
function opt(k,S,h,limit,exact){
 let best=0,hard=0;
 for(let phase=0;phase<(1<<k);phase++){
  let l=new Int32Array(k),u=new Int32Array(k),slack=S;
  for(let j=0;j<k;j++){l[j]=2-(phase>>j&1);slack-=l[j];}if(slack<0)continue;
  for(let j=0;j<k;j++)u[j]=l[j]+(exact?(slack&~1):S-k+1-l[j]-((S-k+1-l[j])&1));
  let t=0;
  for(;t<limit;t++){
   let b=t<h?E[t]:A[t>>>5]>>>(t&31)&1,a=b,z=b,hot=false;
   for(let j=0;j<k;j++){let v=l[j],w=u[j],q=(v^a)&1,m=Math.max(0,v-z,a-w);l[j]=m+((m^q)&1);u[j]=Math.max(w-a,z-v);hot||=u[j]>1;a=v;z=w;}
   if(!hot&&t+1>=h)break;
  }
  if(t>=limit)return null;
  if(t+1>best){best=t+1;hard=phase;}
 }
 return [best,hard];
}
let res=[];
for(let n=1;ps[n]<=20831299;n++){
 let x=(ps[n]-ps[n-1])/2,carry=x&1,h=0;
 for(let i=0;i<Math.min(n,H+1);i++){let y=E[i];E[i]=x;if(x>1)h=i+1;x=Math.abs(x-y);}
 if(E[Math.min(n-1,H)]>1)throw Error("onset "+n);
 for(let j=0;j<A.length;j++){let z=A[j];z^=z<<1;z^=z<<2;z^=z<<4;z^=z<<8;z^=z<<16;A[j]=(z<<1)^(carry?-1:0);carry^=z>>>31;}
 let p=ps[n];if(p===9739339||p===20831299){let k=p===9739339?8:3,S=(ps[n+k]-p)/2;res.push([n,p,k,S,h,opt(k,S,h,W,true),opt(k,S,h,W,false)]);}
}return res;
})();
console.log(result);
if(JSON.stringify(result)!=="[[648518,9739339,8,182,15,[449,228],[453,228]],[1319942,20831299,3,129,12,[294,5],[294,5]]]")throw Error("width");
```
