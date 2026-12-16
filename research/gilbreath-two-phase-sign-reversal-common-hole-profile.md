# Common starts that survive swapping the sign of the shift

The [two-phase common-start histogram](https://github.com/eliottcassidy2000/math/blob/974dc0df4ea4605229ab2d5238e8b98d880cef82/research/gilbreath-complete-phases-exact-joint-start-profile.md) keeps the same direction of the shift. One can also require the same **normalized** start for both directions. Normalize by writing the start as −a·t−35, so that the flat hole uses label t on each chart. Under reversal this keeps t, *not* the physical start modulo p: the second physical start is +a·t−35.

For every prime p≥317, the number of nonzero shift residues a leaving k such holes is:
```
 p mod 8   k=0   k=1   k=2   k=3   k=4
    1       12    30   p-43
    3        0     8    28    28   p-65
    5       12    30   p-43
    7        0     8    28    28   p-65
```
In particular reversing the shift doubles the symmetry of the exceptional **distribution** without making the individual labels agree, and the unique one-start failure at +26 is replaced in the no-shutdown classes by eight one-hole shifts. The stabilization threshold is sharp: at p=313 the histogram is (10,30,272). This still counts local residue starts, not prime packets.

For each t presently available in both complete phase charts, its forbidden labels are those of the same-start calculation together with their negatives. Use the sets of holes attached to a named label, not just their cardinalities: overlapping marks must not be charged twice. Over Q the following check computes the stable histograms by this signed union. Distinct signed labels can collide modulo a prime only if it divides a cross numerator of absolute value at most 438. Below that bound, the direct replay checks every prime from 317 to 438 and the exception at 313.

```js
function profile(ds){
const H=[[0,0,2,9,17,17],[0,2,2,9,17,17]],R=[[51,65,75,87,95],[51,65,75,87,87]];
const d=Math.min(...ds),frames=ds.map((D,i)=>H[i].map((b,j)=>[j,b]).concat(R[i].map((b,j)=>[6-D+j,b])));
const C=ds.map((D,i)=>{const A=new Map();for(let t=6-D;t<=5;t++)for(const [j,b] of frames[i])if(t!==j){
 let n=35-b,k=j-t;const gcd=(u,v)=>v?gcd(v,u%v):Math.abs(u);let g=gcd(n,k)*Math.sign(k);
 const key=[n/g,k/g].join("/");if(!A.has(key))A.set(key,new Set());A.get(key).add(t);
 }return A;});
const Z=new Set(C.flatMap(a=>[...a.keys()]));let out={},s=[0,0,0],only={};let max=0, one=[];
for(const u of Z)for(const v of Z){let [a,b]=u.split("/").map(Number),[c,d]=v.split("/").map(Number);max=Math.max(max,Math.abs(a*d-b*c));}
for(const x of Z){let A=C[0].get(x)??new Set(),B=C[1].get(x)??new Set(),C0=new Set([...A,...B].filter(v=>v>=6-d));let z=[A.size,B.size,C0.size];out[z]=(out[z]??0)+1;if(d===4&&C0.size===3)one.push(x);z.forEach((v,i)=>s[i]+=v);if(C0.size>Math.max([...A].filter(v=>v>=6-d).length,[...B].filter(v=>v>=6-d).length))only[x]=z;}
return {ds,K:Z.size,out,s,only,max,one,C};}

const def={1:[6,2],3:[8,4],5:[2,6],7:[4,8]},
      aim={1:[12,30,22],3:[0,8,28,28,14],5:[12,30,20],7:[0,8,28,28,14]};
const neg=a=>{const [x,y]=a.split('/').map(Number);return [-x,y].join('/')};
for(const m of [1,3,5,7]){
 const {C}=profile(def[m]),d=Math.min(...def[m]),Z=new Set(C.flatMap(x=>[...x.keys()]));
 for(const a of [...Z])Z.add(neg(a));
 let h=Array(d+1).fill(0);
 for(const a of Z){
  const S=new Set();
  for(const w of [a,neg(a)])for(const M of C)for(const t of M.get(w)??[])if(t>=6-d)S.add(t);
  h[d-S.size]++;
  for(const b of Z){const [x,y]=a.split('/').map(Number),[z,v]=b.split('/').map(Number);
   if(Math.abs(x*v-y*z)>438||Math.abs(y)>=311)throw Error('cross numerator');}
 }
 if(h.join()!==aim[m].join())throw Error('signed union');
}
const H=[[0,0,2,9,17,17],[0,2,2,9,17,17]],R=[[51,65,75,87,95],[51,65,75,87,87]];
function direct(p){
 const D=def[p%8],d=Math.min(...D);
 const A=D.flatMap((u,i)=>H[i].map((b,j)=>[j,b]).concat(R[i].map((b,j)=>[6-u+j,b])));
 const h=Array(d+1).fill(0);
 for(let a=1;a<p;a++){
  let k=0;for(let t=6-d;t<=5;t++)if(A.every(([j,b])=>((j-t)*a+b-35)%p&&(-(j-t)*a+b-35)%p))k++;
  h[k]++;
 }
 return h;
}
for(let p=317;p<=438;p+=2){
 if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(d=>p%d===0))continue;
 const h=aim[p%8].slice();h[h.length-1]+=p-1-h.reduce((s,x)=>s+x,0);
 if(h.join()!==direct(p).join())throw Error('small prime');
}
if(direct(313).join()!=='10,30,272')throw Error('sharp boundary');
```
