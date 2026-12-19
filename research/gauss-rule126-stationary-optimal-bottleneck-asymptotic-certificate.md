# Rule 126: certified stationary-optimal bottleneck near 33.449%

Require a crossing-to-panel bijection to retain the *maximum possible number* of equal-column pairs, then minimize its largest move. Write B'_k for this optimum at width 2^k. The existing [unconstrained bottleneck](https://github.com/eliottcassidy2000/math/blob/8db407e0181bb320db801e5160e7ad45837aa19a/research/rule126-bottleneck-column-transport-certified-limit.md) is near 13.954%. Every subsequential limit of B'_k/2^k is in
```
[21920/65536, 21922/65536] = [0.33447265625, 0.334503173828125].
```
This certification does not assume that weak convergence suffices for a bottleneck with disconnected supports. It includes the new matches that could arise when limiting cumulative masses touch exactly. It does not assert convergence at all resolutions.

## Residual measures on a fixed dyadic grid

By [the count-optimal stationary transport](https://github.com/eliottcassidy2000/math/blob/6d0e6933c43789f1360e89168bdadd4e88cad0b2/research/rule126-crossing-panel-exact-column-transport.md), subtract the smaller load in each column on both sides. All surviving columns are purely surplus or deficit. Pair their residual triples in order to attain the optimum (uncrossing does not increase the bottleneck).

Use the shared 17-state carry and its exact Perron row from the unconstrained bottleneck proof. On each dyadic cell where the sign of the difference is fixed, its limiting positive or negative mass is the corresponding cylinder mass of the signed terminal delta, taken with its proper sign. The sign certificate in the stationary-transport note makes this effective: remove redundant initial 1s, then a high prefix 0 is positive, and among the branches 1000,1001,1010,1011 only the last is positive. Except for the final all-ones cell of any grid, splitting each cell at most three more bits resolves the sign throughout. If such a homogeneous limiting cell is exactly zero, its signed terminal vanishes on the entire live core by nonnegativity and the strict positivity of the Perron row. After the freely summed bits have left the transient initial state, the finite value is exactly zero there too. This rules out spurious persistent support from vanishing dyadic cells.

The all-ones cell at depth m has limiting positive mass rho^(-(m−1)) times the positive mass of the upper half, by deleting repeated high ones. Its negative mass scales the same way. With rho=(3+sqrt(17))/2 the upper-half positive mass is 2/[rho^3(rho−1)], from the geometric series of positive 1011 bands, and its negative mass is larger by 2/rho^2 from the midpoint surplus. This handles the one cell not resolved by a finite sign prefix.

## Strict and touching matches

At fixed grid width G, collapse columns in each grid cell to its left endpoint. The ordered coupling pairs exactly those positive/negative cells whose cumulative-mass intervals overlap in positive length. Under finite-width convergence any strictly overlapping pair survives eventually. A pair with intervals separated by a positive gap cannot appear eventually. The only potentially additional pairs are those whose intervals touch at an endpoint, found by checking the neighboring source and target cells when the cumulative totals agree. At G=65536 the largest strict separation is 21921 cells, witnessed by 31663 and 53584. There are 11 interior simultaneous endpoints; the largest additional touching separation is 21697 cells. Thus eventually the collapsed finite bottleneck is exactly 21921 cells. Returning to actual columns changes the normalized displacement by at most one grid cell. This gives the stated interval for all sufficiently large widths. Compare [the finite stationary-versus-unconstrained bottleneck audit](https://github.com/eliottcassidy2000/math/blob/5810ee9f2d15cf13aca4a97e90f45bd7c0a245df/research/rule126-column-transport-bottleneck-versus-move-count.md), which gives 343 versus 143 at width 1024.

## Exact replay

Copy the JavaScript of the [unconstrained bottleneck note](https://github.com/eliottcassidy2000/math/blob/8db407e0181bb320db801e5160e7ad45837aa19a/research/rule126-bottleneck-column-transport-certified-limit.md) up to (not including) the line beginning `let U=[cross]` and run the following in place of its loop (wrap in a function to use the terminal return). It only compares exact pairs over Q(sqrt(17)). Common factors rho^(m+3) and 8D are cleared from masses during comparisons.

```js

const m=16;
const delta=cross.map((x,i)=>x-panel[i]);
const pow=[q(1n)];for(let j=1;j<=4;j++)pow.push(mul(pow[j-1],rho));
const src=[],dst=[];
function units([a,b,d]){const g=8n*D;if(g%d)throw Error([String(g),String(d)]);return [a*(g/d),b*(g/d)];}
const cmp=(x,y)=>sign([x[0]-y[0],x[1]-y[1]]);
function next(s,b){
  if(s===""&&b===1)return "1";
  if(s==="1"&&b===1)return "1";
  if(s===""&&b===0)return "+";
  if(s==="+"||s==="-")return s;
  const k=s+b;return k.length<4?k:k==="1011"?"+":"-";
}
function pack(v,k,i,p){
 if(k===m){
  if(p==="1"){const pp=div(mul(q(2n),rho),minus(rho,q(1n))),nn=plus(pp,mul(q(2n),pow[2]));src.push([i,units(pp)]);dst.push([i,units(nn)]);return;}
  let l=[[0n,0n],[0n,0n]];
  function split(v,p,d){
   if(p!=="+"&&p!=="-"){if(d===3)throw Error("depth");for(let b=0;b<2;b++)split(T(v,b),next(p,b),d+1);return;}
   const [a,b]=sum(v);if(sign([a,b])*(p==="+"?1:-1)<0)throw Error("phase");
   const [x,y,z]=pow[3-d], factor=8n/z;
   let r=p==="+"?0:1, s=r===0?1n:-1n;
   l[r]=[l[r][0]+s*(a*x+17n*b*y)*factor,l[r][1]+s*(a*y+b*x)*factor];
  }split(v,p,0);
  if(sign(l[0]))src.push([i,l[0]]);
  if(sign(l[1]))dst.push([i,l[1]]);
  return;
 }
 for(let b=0;b<2;b++)pack(T(v,b),k+1,2*i+b,next(p,b));
}
let d=cross.map((v,i)=>v-panel[i]);pack(d,0,0,"");
let i=0,j=0,a=src[0][1],b=dst[0][1],M=0,touch=0, ties=0,best=[];
while(i<src.length&&j<dst.length){
 const x=src[i][0],y=dst[j][0],dist=Math.abs(x-y);if(dist>M){M=dist;best=[x,y];}
 const c=cmp(a,b);
 if(c===0){if(i+1<src.length&&j+1<dst.length){ties++;touch=Math.max(touch,Math.abs(x-dst[j+1][0]),Math.abs(src[i+1][0]-y));} i++;j++; a=src[i]?.[1];b=dst[j]?.[1];}
 if(c<0){b=[b[0]-a[0],b[1]-a[1]];a=src[++i]?.[1];}
 if(c>0){a=[a[0]-b[0],a[1]-b[1]];b=dst[++j]?.[1];}
}
if(i!==src.length||j!==dst.length)throw Error("different totals "+[i,j,src.length,dst.length]);
return {m,M,touch,ties,best,src:src.length,dst:dst.length};

```

This concerns only the fixed public Rule 126 orbit, not a Rule 30 prize or a prime-gap result.
