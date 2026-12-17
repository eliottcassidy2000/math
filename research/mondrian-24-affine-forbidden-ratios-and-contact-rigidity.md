# Twenty-four Mondrian tiles: affine wall spectrum and rigid contacts

[Slaughter’s 24-piece rectangular certificate](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle) uses a common area and distinct shapes up to rotating each tile. The archive gives the construction in Lean and an exact computer-assisted lower bound on piece count rather than a Lean lower-bound proof. Here is information one can read directly from the coordinate file without repeating the minimality computation.

Divide the vertical coordinate by two to obtain the primitive 16128×6600 diagram with area A=4435200 per tile. Its distinct widths are w_i; the corresponding heights are A/w_i. Let a,b>0 be horizontal and vertical scale factors. A tile turns square or a pair becomes congruent by rotation **if and only if** r=a/b hits a wall A/(w_i w_j), allowing i=j for square walls. Indeed the transformed dimensions of tile i are (aw_i,bA/w_i). All widths are different, so equality without rotation is impossible; the two swapped equalities are equivalent to the same product equation.

The 300 unordered pairs allowing repetition yield **262 distinct walls**: 228 single, 30 double and 4 triple. There are 24 different square walls; the largest number of tile coincidences at any one wall is three. Beyond the two reversed pairs already known at r=1, the only positive *integer* walls are r=2 and r=3, involving respectively tiles 4/14 and 1/12. The nearest walls bracketing r=1 are 55/56 and 36/35 (witnesses 17/19 and 12/21). The ratio 275/672 that makes the *outer canvas* square is not a tile wall. This exact construction therefore works for every positive integer width-only scale except 1, 2, and 3; the original rectangle uses (a,b)=(1,2). These statements stay within the one named affine class.

The unlabeled physical contact graph joins tiles sharing a positive-length side segment. It has **58 edges**, split 31 horizontal seams and 27 vertical seams. Mark all vertices alike, then refine a tile's color by its old color and the multiset of its neighboring colors. After three rounds there are 5, 20, and 24 colors. Thus the contact graph is rigid even without tile lengths, compass directions, outer boundary marks, or the number labels. In particular its piece count 24 is not the order of a hidden S4 acting as a symmetry of this tiling. Contrast the exact free relabeling action on four transitive tournament vertices: all 4! permutations give distinct labeled orientations. Same number, different mechanism.

## Exact replay
```js
const D=[[1,0,0,768,11550],[2,768,0,1280,6930],[3,2048,0,14080,630],[4,2048,630,1408,6300],[5,3456,630,12672,700],[6,3456,1330,1584,5600],[7,5040,1330,11088,800],[8,5040,2130,1848,4800],[9,6888,2130,7700,1152],[10,14588,2130,1540,5760],[11,6888,3282,5775,1536],[12,12663,3282,1925,4608],[13,6888,4818,4200,2112],[14,11088,4818,1575,5632],[15,768,6930,1920,4620],[16,2688,6930,6720,1320],[17,9408,6930,1680,5280],[18,12663,7890,3465,2560],[19,2688,8250,2688,3300],[20,5376,8250,1792,4950],[21,7168,8250,2240,3960],[22,11088,10450,5040,1760],[23,0,11550,5376,1650],[24,7168,12210,8960,990]];
const X=[...new Set(D.flatMap(([,x,y,w,h])=>[x,x+w]))].sort((a,b)=>a-b);
const Y=[...new Set(D.flatMap(([,x,y,w,h])=>[y,y+h]))].sort((a,b)=>a-b);
if(X[0]!==0||X.at(-1)!==16128||Y[0]!==0||Y.at(-1)!==13200||
 !D.every(([,x,y,w,h])=>w>0&&h>0&&w*h===8870400&&w!==h)||
 new Set(D.map(([,x,y,w,h])=>[Math.min(w,h),Math.max(w,h)].join())).size!==24)throw Error("tiles");
for(let i=0;i<X.length-1;i++)for(let j=0;j<Y.length-1;j++)
 if(D.filter(([,x,y,w,h])=>x<=X[i]&&x+w>=X[i+1]&&y<=Y[j]&&y+h>=Y[j+1]).length!==1)throw Error("coverage");
const gcd=(a,b)=>b?gcd(b,a%b):a;
const F=new Map;
for(let i=0;i<24;i++)for(let j=i;j<24;j++){
 const p=D[i][3]*D[j][3],g=gcd(4435200,p),k=[4435200/g,p/g].join("/");
 F.set(k,(F.get(k)??0)+1);
}
const H=[0,0,0,0];for(const f of F.values())H[f]++;
if(H.join()!=="0,228,30,4"||F.has("275/672")||
 [...F.keys()].filter(k=>k.endsWith("/1")).sort().join()!=="1/1,2/1,3/1")throw Error("wall spectrum");
const A=D.map(([,x,y,w,h],i)=>D.flatMap(([,X,Y,W,H],j)=>{
 const h0=Math.min(x+w,X+W)>Math.max(x,X)&&(y+h===Y||Y+H===y);
 const v0=Math.min(y+h,Y+H)>Math.max(y,Y)&&(x+w===X||X+W===x);
 return i!==j&&(h0||v0)?[j]:[];
}));
let c=Array(24).fill(0),sizes=[];
for(let r=0;r<3;r++){
 const C=A.map((N,i)=>[c[i],...N.map(j=>c[j]).sort((a,b)=>a-b)].join(","));
 const classes=[...new Set(C)];c=C.map(x=>classes.indexOf(x));sizes.push(classes.length);
}
if(A.reduce((s,L)=>s+L.length,0)!==116||sizes.join()!=="5,20,24")throw Error("contact graph");
```
