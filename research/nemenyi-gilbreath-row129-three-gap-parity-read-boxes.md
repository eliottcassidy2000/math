# Seven parity-read boxes for the three-gap row-129 merger

Freeze actual prime ancestry through 80,420,101, as in the [three-even-gap calculation](https://github.com/eliottcassidy2000/math/blob/0dc6a83e58efca5083998fc0921bba8fb70a950b/research/nemenyi-gilbreath-row129-three-terminal-gap-boxes.md), but now allow **all positive integer** synthetic gaps (u,v,w). At row 129 the new right edge is forced, from a box promise and **one parity bit**, to
[
1\mathbin{\mathrm{XOR}}((v+w)\bmod2)
]
exactly on the origin-anchored boxes contained in one of these seven maximal boxes:
```
u cap       v cap   w cap
unbounded      21       1
84             82      71
84             83       1
 2             82      75
 2              2      76
 2              1      77
 1              2      81
```
Every cap is inclusive. The bit can be supplied by the displacement modulo four across the final two half-gaps; no individual parity readings are needed. The first gap's parity does not enter the formula. The largest box with an essential finite bound in u has 489,048 triples. Among the necessary axis window (v\le83,w\le81), there are 980 individual pairs that give binary output for every positive u, not just the 21 pairs in the maximal unbounded origin-anchored rectangle.

## Exact proof

Modulo two, the only selected positions in the length-130 cone are offsets 0, 1, 128, and 129, since 129 has binary support at bits 0 and 7. The frozen contribution is 1, independently checked by the literal replay. Gap u lies at offset 127 and drops out; v and w are the two remaining selected positions. Therefore the desired box property is exactly output binarity, not constant output one.

With u=w=1, v=84 gives 2; with u=v=1, w=82 gives 2. These witnesses bound all candidate origin boxes in the latter two coordinates. For each of the 83×81 pairs in the remaining window, propagate the piecewise-affine functions of u through the fixed diagonal, keeping u an integer on a domain with no upper bound. The absolute value of a difference is handled by the same exact integer breakpoint split as in the even-gap note. A piece either agrees identically with the parity target, or gives an explicit smallest u failing it. Taking the minimum failure over each two-dimensional prefix gives its largest allowed u cap. Removing the dominated triples gives the seven rows displayed above. The replay verifies the axis witnesses, the 980 unbounded slices, and the exact list; it never replaces the infinite last piece with a sampled cutoff.

This is a normalized row-129 statement at a fixed local ancestry. It is not a certificate of primality of the synthetic endpoints, not a bound on a general three-gap tail, and not the original prime-2 left wall.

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
const u=[[[1,Infinity,1,0]]];
for(const x of B)u.push(diff(u.at(-1),fconst(x)));
function V(v){const c=[fconst(v)];for(const x of u)c.push(diff(c.at(-1),x));return c;}
function finish(v,w){let f=fconst(w);for(const x of v)f=diff(f,x);return f;}

function apex(u,v,w){const x=G.concat([u,v,w]);for(let i=x.length;i>1;i--)for(let j=0;j<i-1;j++)x[j]=Math.abs(x[j]-x[j+1]);return x[0];}
function first(f,r){for(const [l,h,a,b] of f){if(a*l+b!==r)return l;if(a&&l<h)return l+1;}return Infinity;}
let vLim=0,wLim=0;
for(let v=1;;v++)if(apex(1,v,1)>1){vLim=v-1;break;}
for(let w=1;;w++)if(apex(1,1,w)>1){wLim=w-1;break;}
const E=Array.from({length:vLim+1},()=>new Float64Array(wLim+1).fill(Infinity));
let peak=0,positions=[];
for(let v=1;v<=vLim;v++){const vs=V(v);for(let w=1;w<=wLim;w++){const z=finish(vs,w),r=1^((v+w)&1);const q=first(z,r);E[v][w]=q;peak=Math.max(peak,z.length);if(q===Infinity)positions.push([v,w,r]);}}
const box=Array.from({length:vLim+1},()=>new Float64Array(wLim+1).fill(Infinity)),all=[];
for(let v=1;v<=vLim;v++)for(let w=1;w<=wLim;w++){box[v][w]=Math.min(E[v][w],box[v-1][w],box[v][w-1]);if(box[v][w]>1)all.push([box[v][w]-1,v,w]);}
const cap=all.filter(B=>!all.some(A=>A!==B&&A.every((x,j)=>x>=B[j])&&A.some((x,j)=>x>B[j])));
const shape=Array.from({length:vLim},(_,i)=>i+1).map(v=>{const S=positions.filter(x=>x[0]===v);return [v,S.length,S[0]?.[1],S.at(-1)?.[1]];}).filter(x=>x[1]);
const res={vLim,wLim,peak,points:positions.length,cap,shape};

const L=cap.map(x=>x.join()).sort().join(";");
if(L!==["1,2,81","2,1,77","2,2,76","2,82,75","84,82,71","84,83,1","Infinity,21,1"].sort().join(";")||
 vLim!==83||wLim!==81||peak!==164||positions.length!==980||
 apex(1,84,1)!==2||apex(1,1,82)!==2)throw Error(res);

```
