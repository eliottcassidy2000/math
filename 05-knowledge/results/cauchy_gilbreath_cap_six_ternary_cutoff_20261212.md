# Cap-six prime windows enter the ternary alphabet at depth 51

A window of 52 successive gaps of size at most 12, among consecutive primes above 17, gives a 51st absolute difference of the half-gaps in \(\{0,1,2\}\). An admissible example reaches 3 at depth 50, so the cutoff is sharp for the admissibility model, not claimed to be met by an actual prime block. The bound uses the wheel through 19 and a short check for the prime starting at 19. It neither contracts the remaining 2s nor treats arbitrarily large gaps.

This advances the [cap-six two-drop bound](./cauchy_gilbreath_cap_six_second_maximum_drop_20261212.md), where all cells from depth 28 onward are at most 3. The new ingredient is the *last* occurrence of height 4 in the particular cone, even though 4 need not disappear everywhere on that same row of the full triangle.

## Case 1: no 4 in the cone from row 3 onward

From row 3 all entries are at most 4 by the earlier max test. In this case they are bounded by 3 in the entire cone. An apex 3 at row 51 forces its row-3 ancestors into \(\{0,3\}\). Build the same graph as in the previous note but with third-row output alphabet \(\{0,3\}\). On the wheel modulo 1155 it is acyclic and has longest path 38, whereas this cone requires 49 such entries.

## Case 2: a last row containing 4

Write \(j\) for the last height with a 4 in the cone. The previous theorem gives \(3\le j\le27\). From row \(j+1\) through the apex the cone is bounded by 3, so an apex of 3 forces all its row-\(j+1\) ancestors to lie in \(\{0,3\}\). All adjacent values along the row-\(j\) portion must then have the same residue mod 3. At least one is 4, so this entire portion is in \(\{1,4\}\).

Anchor at its **leftmost** 4. The earlier \(\{0,4\}\) graph gives every possible raw word of length \(j+1\) for that anchor: it reads height 3 and uses the exact high-bit Pascal probe for row \(j\). Extend to the left, accepting only a new row-\(j\) value 1, and to the right accepting 1 or 4. Each extension uses the neighboring \(j+1\) raw gaps to test the next value exactly, while the entire assembled raw word must retain a hole modulo 13, 17 and 19. Every prime window above 19 has these holes. There are 390,136 recursive visits over the 25 anchor heights, and *not one* such branch reaches 52 gaps. Thus no additional cancellation assumption is needed for the upper bound. The only smaller eligible start, 19, has the gap \(127-113=14\) within its first 52 gaps, so does not qualify.

For the lower witness below, the literal 51-gap integer word reaches 3 at height 50 and passes every relevant offset-residue test through 47. Its span and parity are not used to assume a prime realization. The code uses separate residue and comparison records, in the same spirit as Hardy's weighted extinction work: a genuine integer row condition is applied before relying on a linear read.

## Exact replay


```js
const D=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));
function build(P,F=[0,4]){
 const W=P.reduce((a,b)=>a*b),V=new Uint8Array(W),id=(x,a,b,c)=>x*216+(a-1)*36+(b-1)*6+c-1,G=new Map();for(let x=0;x<W;x++)V[x]=+P.every(p=>x%p);
 for(let x=0;x<W;x++)if(V[x])for(let a=1;a<=6;a++)if(V[(x+2*a)%W])for(let b=1;b<=6;b++)if(V[(x+2*a+2*b)%W])for(let c=1;c<=6;c++)if(V[(x+2*a+2*b+2*c)%W]){
 const e=[];for(let d=1;d<=6;d++)if(V[(x+2*(a+b+c+d))%W]){const z=D(D(D([a,b,c,d])))[0];if(F.includes(z))e.push([id((x+2*a)%W,b,c,d),+(z!==0),d])}G.set(id(x,a,b,c),e);
 }
 return G;
}

const W=1155,V=Array.from({length:W},(_,x)=>x%3&&x%5&&x%7&&x%11);
const extra=[13,17,19];
function ok(w){const x=[0];for(const g of w)x.push(x.at(-1)+2*g);return !extra.some(p=>p<=x.length&&new Set(x.map(q=>q%p)).size===p)}
function val(a){a=[...a];for(let j=a.length-1;j>0;j--)for(let i=0;i<j;i++)a[i]=Math.abs(a[i]-a[i+1]);return a[0]}
const B=new Map();function rd(w){let z=w.join('');let r=B.get(z);if(r===undefined){r=val(w);if(B.size<500000)B.set(z,r)}return r}
function anchors(){
 const G=build([3,5,7,11]), A=Array.from({length:28},()=>[]);
 function add(j,x,w){if(j<=27&&ok(w))A[j].push({x,w})}
 function wlk(u,n,m,w,x){
   for(const [v,b,c] of G.get(u)){
     const g=[...w,c];if(!ok(g))continue;
     const z=m|(BigInt(b)<<BigInt(n));let f=0n;
     for(let t=n;;t=(t-1)&n){f^=(z>>BigInt(t))&1n;if(!t)break}
     if(f)add(n+3,x,g);
     if(n+3<27)wlk(v,n+1,z,g,x);
   }
 }
 for(const u of G.keys())wlk(u,0,0n,[(u%216/36|0)+1,(u%36/6|0)+1,u%6+1],u/216|0);
 return A;
}
function attack(j,A,target,lim=40000000){
 let nodes=0,terminal=0,win=null;
 const depths=target-j;const tap=[];for(let t=depths;;t=(t-1)&depths){tap.push(t);if(!t)break}
 function right(w,e,n,left,bits){
   if(++nodes>lim)throw Error('resource cap at j='+j);
   if(n===0){terminal++;let f=0;for(const u of tap)if(u>=left)f^=bits[u-left];if(f){win={w,val:val(w)};return true}return false}
   const core=w.slice(-j);
   for(let g=1;g<=6;g++){const y=(e+2*g)%W;if(!V[y])continue;const z=rd([...core,g]);if(z!==1&&z!==4)continue;
     const u=[...w,g];if(!ok(u))continue;
     if(right(u,y,n-1,left,[...bits,+(z===4)]))return true;
   }
   return false;
 }
 function left(w,x,e,n,l){
   if(++nodes>lim)throw Error('resource cap at j='+j);
   if(right(w,e,n,l,[1]))return true;
   if(n===0)return false;
   const core=w.slice(0,j);
   for(let g=1;g<=6;g++){const y=(x-2*g+W)%W;if(!V[y]||rd([g,...core])!==1)continue;
     const u=[g,...w];if(ok(u)&&left(u,y,e,n-1,l+1))return true;
   }
   return false;
 }
 for(const {x,w} of A){const e=(x+2*w.reduce((a,b)=>a+b,0))%W;if(left(w,x,e,depths,0))break}
 return {j,anchors:A.length,nodes,terminal,win};
}
const test=build([3,5,7,11],[0,3]),ind=new Map([...test.keys()].map(u=>[u,0])),L=new Map();
for(const E of test.values())for(const [v] of E)ind.set(v,1+ind.get(v));
const Q=[...test.keys()].filter(u=>!ind.get(u));let h=0;
for(let i=0;i<Q.length;i++)for(const [v] of test.get(Q[i])){
 L.set(v,Math.max(L.get(v)??0,1+(L.get(Q[i])??0)));h=Math.max(h,L.get(v));
 ind.set(v,ind.get(v)-1);if(!ind.get(v))Q.push(v);
}
if(Q.length!==test.size||h!==38)throw Error('no-anchor graph');
const A=anchors();
let nodes=0;
for(let j=3;j<=27;j++){
 const r=attack(j,A[j],51);nodes+=r.nodes;
 if(r.terminal||r.win)throw Error('anchor extension');
}
if(nodes!==390136)throw Error('visit count');
const w=[5,1,2,1,6,3,2,1,2,6,1,6,3,2,3,4,5,1,6,5,4,5,4,3,2,3,3,6,3,6,1,6,3,6,6,5,4,3,6,5,4,5,1,6,5,4,5,4,3,2,3];
const p=[];for(let i=2;i<=700;i++)if(p.every(q=>i%q))p.push(i);
const sites=[0];for(const g of w)sites.push(sites.at(-1)+2*g);
if(w.length!==51||val(w)!==3||p.filter(q=>q<=sites.length).some(q=>new Set(sites.map(x=>x%q)).size===q))
 throw Error('admissible lower word');
const i=p.indexOf(19),small=p.slice(i+1,i+53).map((v,j)=>v-p[i+j]);
if(small.length!==52||!small.includes(14))throw Error('small prime');
console.log({noAnchorLongest:h,nodes,depth50:val(w)});
```
