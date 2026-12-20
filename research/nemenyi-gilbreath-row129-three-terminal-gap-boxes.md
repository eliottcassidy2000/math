# Two sharp boxes for the three-gap row-129 merger

Freeze the actual consecutive-prime ancestry through **80,420,101** (one prime before the fixed point in [the two-terminal-gap study](https://github.com/eliottcassidy2000/math/blob/80b878e4ac8bb965b63643b18b76c943aadffa5aa152414/abstract-concepts/gilbreath-row129-two-terminal-input-affine-bands.md)). Append three synthetic **positive even** half-gaps (u,v,w). An origin-anchored box means that each gap ranges over all positive even values up to its indicated cap, which may be infinite. At row 129 the new rightmost cell equals 1 throughout a box **if and only if** it is contained in one of the two maximal boxes:
```
u <= 84, v <= 82, w <= 76       (65,436 triples)
u arbitrary, v <= 22, w <= 42  (231 pairs of later gaps)
```
The first box has three sharp caps. For the second, raising either finite cap admits a counterexample already at (u=86): ((86,24,2)) and ((86,2,44)) give 3. No bound or exact reading of u is needed in the second box.

The **full cross-section** with u arbitrary, restricted to the necessary origin-box axis window (v\le82,w\le76), is also simple: there are 330 pairs, exactly
[
 v\le40,\qquad \max(2,2v-42)\le w\le42,\qquad v,w\text{ positive even.}
]
This set is not a rectangle. For example (40,38) works for every u, (40,36) does not, and the putative next tip (42,42) fails. The claim of 330 does not count isolated pairs outside the axis window.

## Exact symbolic fold

A depth-129 cell uses the last 130 half-gaps, so the actual part of this cone is precisely the 127 gaps ending at the anchor. Trial division gives its start at prime 80,418,167. Form its right-ending diagonal B. For the first input set (u=2x) on the integer domain (x\ge1). At every fold retain the exact piecewise-affine function of x, not a numerical range. On each overlapping interval of two functions, their difference is affine. Split its integer interval at the zero if present, take the correct sign on either part, and merge adjacent equal affine pieces. This uses a finite list with an actual unbounded final interval. Repeat along the right diagonals for v and w. The largest final list in the axis window has 86 pieces. There is no upper bound on x in the calculation.

At u=w=2, v=84 gives 3; at u=v=2, w=78 gives 3. These two direct witnesses bound the axis window for all origin-anchored boxes. For each fixed (v,w), the affine pieces give the first bad u, if any. Taking the minimum first bad value over the two-dimensional prefix of pairs gives the maximum possible first cap for that box. All pairs in the axis window pass through u=84, and every box outside the unbounded cross-section has a first failure no later than u=86. The replay checks both statements and the cross-section formula. Endpoints are synthetic, so this is not a primality or consecutive-adjacency claim for the appended values.

## Replay
```js
const prime=n=>{if(n<2)return false;for(let k=2;k*k<=n;k++)if(n%k===0)return false;return true;};
const A=[80420101];for(let x=A[0]-2;A.length<128;x-=2)if(prime(x))A.unshift(x);
const G=A.slice(1).map((p,i)=>(p-A[i])/2);const tmp=G.slice(),B=[];
for(let i=0;i<G.length;i++){B.push(tmp[G.length-1-i]);for(let j=0;j<G.length-1-i;j++)tmp[j]=Math.abs(tmp[j]-tmp[j+1]);}
const fconst=x=>[[1,Infinity,0,x]];
function diff(F,G){
 let i=0,j=0,Y=[];
 function push(l,h,a,b){if(l>h)return;const p=Y.at(-1);
  if(p&&p[1]+1===l&&p[2]===a&&p[3]===b)p[1]=h;else Y.push([l,h,a,b]);}
 while(i<F.length&&j<G.length){
  const [l0,h0,a0,b0]=F[i],[l1,h1,a1,b1]=G[j],l=Math.max(l0,l1),h=Math.min(h0,h1),a=a0-a1,b=b0-b1;
  if(a===0)push(l,h,0,Math.abs(b));
  else if(a>0){const z=Math.ceil(-b/a);push(l,Math.min(h,z-1),-a,-b);push(Math.max(l,z),h,a,b);}
  else{const z=Math.floor(-b/a);push(l,Math.min(h,z),a,b);push(Math.max(l,z+1),h,-a,-b);}
  if(h0<=h1)i++;if(h1<=h0)j++;
 }
 return Y;
}
const u=[[[1,Infinity,2,0]]];
for(const x of B)u.push(diff(u.at(-1),fconst(x)));
function V(v){const c=[fconst(v)];for(const x of u)c.push(diff(c.at(-1),x));return c;}
function finish(v,w){let f=fconst(w);for(const x of v)f=diff(f,x);return f;}
function firstBad(f){for(const [l,h,a,b] of f){if(a*l+b!==1)return l;if(a&&l<h)return l+1;}return Infinity;}
const rawApex=(u,v,w)=>{const x=G.concat([u,v,w]);for(let i=x.length;i>1;i--)for(let j=0;j<i-1;j++)x[j]=Math.abs(x[j]-x[j+1]);return x[0];};
if(rawApex(2,84,2)!==3||rawApex(2,2,78)!==3||!prime(A.at(-1)))throw Error("axis");
const edges=[...Array(42)].map(()=>new Float64Array(39).fill(Infinity));
let points=0,peaks=0,fib={};
for(let v=1;v<=41;v++){
 const z=V(2*v);
 for(let w=1;w<=38;w++){
  const y=finish(z,2*w),h=firstBad(y);edges[v][w]=h;
  if(h===Infinity)points++;
  peaks=Math.max(peaks,y.length);if(h<Infinity)fib[h]=(fib[h]??0)+1;
 }
}
const box=[...Array(42)].map(()=>new Float64Array(39).fill(Infinity));
for(let v=1;v<=41;v++)for(let w=1;w<=38;w++)box[v][w]=Math.min(edges[v][w],box[v-1][w],box[v][w-1]);
const front=[];
for(let v=1;v<=41;v++){
 let w=38;while(w&&box[v][w]!==Infinity)w--;
 front.push([v*2,w*2]);
}
const pareto=front.filter(([_,w],i)=>w>0&&(i===40||w>front[i+1][1]));
let finite=[];
for(let v=1;v<=41;v++)for(let w=1;w<=38;w++)if(Number.isFinite(box[v][w]))finite.push([2*(box[v][w]-1),2*v,2*w,(box[v][w]-1)*v*w]);
finite.sort((a,b)=>b[3]-a[3]);
const r={anchor:A.at(-1),points,peaks,fib,pareto,maxFinite:finite.slice(0,5),allFirstGapTestAtBase:edges[1][1],front};

if(A[0]!==80418167||A.at(-1)!==80420101||r.points!==330||
 String(r.pareto)!=="22,42"||String(r.maxFinite[0])!=="84,82,76,65436"||
 rawApex(86,2,44)!==3||rawApex(86,24,2)!==3||
 rawApex(86,42,42)!==3)throw Error(r);
for(let v=1;v<=41;v++)for(let w=1;w<=38;w++){
 const every=2*v<=40&&2*w>=Math.max(2,4*v-42)&&2*w<=42;
 if((edges[v][w]===Infinity)!==every||edges[v][w]<43)throw Error([v,w]);
}
if(!finite.every(x=>x[0]<=84&&x[1]<=82&&x[2]<=76))throw Error("finite frontier");

```
