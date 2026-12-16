# An exact three-choice Mondrian box with two exposed shapes and private fillers

The [three-choice/two-signature target](https://github.com/eliottcassidy2000/math/blob/f43e6081ff84657e80b078b226780666461fa6f2/research/mondrian-signature-menu-exact-complexity-boundary.md) has three separate geometric requirements: build several alternatives in a fixed box, arrange the required cross-site signature equalities, and forbid unlisted alternatives. Here the first requirement has a direct exact witness, with all fillers private across the exhibited alternatives. The other two are not proved. The shape labels are marked by exact dimensions, not just a count, in the spirit of the archive's [fixed-fiber ledger](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/fixed-fiber-ledger).

## Four alternatives in the identical 2-by-1 box

Use the [42-piece square prototype](https://github.com/skyho0526/perfect-mondrian-partition/blob/17e4caa35884f07043b6e4f767c47334f754e091/PerfectMondrian/Final.lean). A leaf O means an axiswise affine copy of that prototype, and S means a single exposed rectangle. A macro cut V is vertical (children side by side), H horizontal (children stacked). Always divide a parent in the ratio of the numbers of atomic tiles in its two children, counting O as 42 and S as 1. This makes the final atomic areas equal, even though the macro rectangles have different areas and aspect ratios. The slicing obstruction for equal-area congruence is not violated: individual 42-piece leaves are not sliced into their atomic pieces by these cuts.

The following choices all tile the **same** rational 2-by-1 box with 86 rectangles of area 1/43:

| Choice | Macro tree | Exposed side pairs before scaling |
|---|---|---|
| A | V(O,H(S,V(O,S))) | (44/43, 1/44), (44/1849, 43/44) |
| B | H(O,V(S,H(O,S))) | (1/22, 22/43), (43/22, 22/1849) |
| C | V(S,H(O,V(O,S))) | (1/43, 1), (85/1849, 43/85) |
| Reserve | H(S,V(O,H(O,S))) | (2, 1/86), (86/85, 85/3698) |

All **344** unordered side pairs across the four choices are different, not just the six exposed pairs in the first three choices. The calculation uses exact reduced rational widths and heights and regards a swapped pair as the same shape. The scaled box with integer side lengths is 2L by L, where L=9,446,532,834,816,000 is the lcm of the width and height denominators for these four alternatives. The macro coordinates are integer on that grid as well: in any rectangular tiling, an x-coordinate of a vertical side is a sum of widths along a horizontal slice just inside that side's vertical extent, avoiding all horizontal seams, and analogously for y.

Put the reserve tiling in the lower half of a 2L-by-2L square and any of A,B,C in the upper half. This gives three explicit **172-tile perfect Mondrian partitions of the same integer square**, with identical lower half, two named exposed shapes in the variable half, and no reuse of any shape between variable alternatives. This is not a minimum square-side construction.

## What remains open in this construction

There is no arbitrary labeling step here. For example, independently stretching this entire box preserves the ratio between the two exposed oriented widths of a given choice, and therefore cannot encode freely chosen labels on both. A hard signature-selection instance needs shared shape labels at prescribed pairs of sites, not six mutually distinct labels at one site. We also have not ruled out any other tilings of this box. Thus the witness supplies a geometric menu and private fillers, not a reduction.

## Exact replay

Supply the tuples from the pinned exampleRects definition in order x0,y0,x1,y1. This checks the input tiling by containment, disjoint interiors and total area, all final tile areas, the 344 shape labels, and the common integer scale. Construction of the positions is by the ordered cuts above.

~~~js
// Supply the 42 rectangles from the pinned Lean definition as R.
function verify(R) {
const N=1366041600n;
if(R.length!==42)throw Error("prototype count");
for(let i=0;i<R.length;i++){
 const [x,y,a,b]=R[i];
 if(!(0<=x&&x<a&&a<=Number(N)&&0<=y&&y<b&&b<=Number(N)))throw Error("bounds");
 if(42n*BigInt(a-x)*BigInt(b-y)!==N*N)throw Error("prototype area");
 for(let j=0;j<i;j++){const [u,v,c,d]=R[j];
 if(!(a<=u||c<=x||b<=v||d<=y))throw Error("prototype overlap");}
}
const gcd=(a,b)=>b===0n?a:gcd(b,a%b);
const lcm=(a,b)=>a/gcd(a,b)*b;
const f=(a,b)=>{const g=gcd(a,b);return [a/g,b/g];};
const mul=([a,b],[c,d])=>f(a*c,b*d);
const scale=(u,v,w)=>mul(u,f(v,w));
const trees=[
 ["V","O",["H","S",["V","O","S"]]],
 ["H","O",["V","S",["H","O","S"]]],
 ["V","S",["H","O",["V","O","S"]]],
 ["H","S",["V","O",["H","O","S"]]]
];
const count=t=>t==="S"?1n:typeof t==="string"?42n:count(t[1])+count(t[2]);
function dim(t,w,h,out){
 if(t==="S"){out.push([w,h,true]);return;}
 if(typeof t==="string"){
  for(const [a,b,c,d] of R){let x=BigInt(c-a),y=BigInt(d-b);if(t==="T")[x,y]=[y,x];out.push([scale(w,x,N),scale(h,y,N),false]);}return;
 }
 const [dir,A,B]=t,n=count(t);
 for(const u of [A,B])dim(u,dir==="V"?scale(w,count(u),n):w,dir==="H"?scale(h,count(u),n):h,out);
}
const bank=new Set(),r=[];
let L=1n;
for(const t of trees){let D=[];dim(t,[2n,1n],[1n,1n],D);if(D.length!==86)throw Error("count");
 let m=[];
 for(const [w,h,q] of D){
  const ar=mul(w,h);if(ar.join()!=="1,43")throw Error("area");
  const [a,b]=[w.join("/"),h.join("/")].sort(),s=a+":"+b;if(bank.has(s))throw Error("congruence");bank.add(s);
  L=lcm(lcm(L,w[1]),h[1]);if(q)m.push([w.join("/"),h.join("/")]);
 }r.push(m);
}
if(L!==9446532834816000n||bank.size!==344)throw Error("scale or count");
return {L:String(L),square:String(2n*L),r,count:bank.size};
}
~~~
