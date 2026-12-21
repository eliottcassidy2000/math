# K5 physical probes: a quartic endpoint register, no affine two-probe shortcut

[Shannon's enlarged path-subset bank](https://github.com/eliottcassidy2000/math/blob/87503a92ec0a71f60c1ce8ba8362d60b02916ebb/research/shannon-chan-pak-k5-ten-adaptive-strong-border-query-budget.md) prices actual probes. The [reachable-transcripts card](https://github.com/eliottcassidy2000/abstract-structures/blob/ae1b04a595c4f5b68d6c9bbc1f937c3f57cd992c/abstract-concepts/reachable-transcripts-versus-linear-cut-rank.md) suggests testing which cancellations can actually be implemented with two physical columns. Here **no pair of distinct response columns, modulo complement, XORs to an affine function of the ten unknown arcs**. Just 501 quartic signatures suffice to group all 23,576 response classes, but the degree-two and higher part distinguishes every class.

## The top layer is a symmetric endpoint statistic

Write x_i for the public four-bit vector recording arcs from core vertex i to the four increasing border vertices. For a core Hamilton path with endpoints i,j, the coefficient of its four unknown edge variables in the Boolean normal form of (H−1)/2 mod 2 is
```
1 + x_i^T U (1+x_j) + x_j^T U (1+x_i)    over F2,
U_ab = 1 when b−a is 1 or 2, and 0 otherwise.
```
There are six undirected Hamilton paths per named endpoint pair, so the apparently 60-dimensional top monomial list is encoded by just ten endpoint marks.

Use the [odd-cycle formula](https://arxiv.org/abs/2307.05569) underlying Shannon's compiler. Four distinct unknown arcs in a simple cycle must occur as one path through all five core vertices: a degree-four subset of a core path/cycle has exactly this form when the cycle includes any border at all. If it does not, it comes from the core-only five-cycle completed by the edge ij. Its two opposite orientations cancel the degree-five term and together contribute the displayed constant one. In the mixed case the border segment is nonempty, increasing, and of even cardinality, so it starts at a and ends at some b>a. A choice of the interior subset contributes iff its size is even; the parity of that subset count is one for zero or one intervening vertex and zero otherwise. The two path directions give the remaining two terms. No higher degree survives. The proof of the endpoint formula also applies to the top degree n−1 on an odd n-vertex core with a transitive border.

## Exact census

For all 23,576 distinct nonconstant truth columns up to complement, the degrees are exactly four. The number of distinct signatures when discarding every term below degree d is:
```
d   signatures
4   501
3   23471
2   23576
1   23576
```
Thus quartic data alone are very far from the whole probe, yet all nonlinear data together already distinguish every column. A contrast of two distinct columns still has degree at least two; this is sharp, as degree-three-and-higher has 95 two-element fibers and one eleven-element fiber. One cannot recover an individual unknown arc by simply subtracting two mask measurements. This is a restriction on a two-probe **linear contrast**, not a lower bound against arbitrary nonlinear decoding or about the open 11–14 fixed-query bracket.

## Replay

The bank compiler below is Shannon's; the new checks perform Boolean Möbius inversion and verify all 1,414,560 endpoint-coefficient predictions.
```js
console.log((()=>{

function compile(n){
 const m=n-1,N=2*n-1,C=1<<(n*(n-1)/2),full=(1n<<BigInt(C))-1n;
 let arc=Array.from({length:n},()=>Array(n).fill(0n)),b=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  let z=0n;for(let k=0;k<C;k++)if(k>>b&1)z|=1n<<BigInt(k);
  arc[i][j]=z;arc[j][i]=full^z;b++;
 }
 let poly=new Map();
 function ext(x,y,P,Q,V){if(x<n&&y<n)return [P,Q,V&arc[x][y]];
  if(x>=n&&y>=n)return [P,Q,x<y?V:0n];if(x<n)return [P|1<<(x*m+y-n),Q,V];return [P,Q|1<<(y*m+x-n),V]}
 function dfs(start,last,used,len,P,Q,V){
  if(len>=3&&(len&1)){let [p,q,v]=ext(last,start,P,Q,V);if(v)for(let z=q;;z=(z-1)&q){let k=p|z;poly.set(k,(poly.get(k)||0n)^v);if(!z)break}}
  for(let j=start+1;j<N;j++)if(!(used>>j&1)){let [p,q,v]=ext(last,j,P,Q,V);if(v)dfs(start,j,used|1<<j,len+1,p,q,v)}
 }
 for(let s=0;s<N;s++)dfs(s,s,1<<s,1,0,0,full);
 function perm(a){if(!a.length)return [[]];let r=[];for(let i=0;i<a.length;i++)for(let p of perm(a.slice(0,i).concat(a.slice(i+1))))r.push([a[i],...p]);return r}
 let banks=new Set([0]),BP=perm(Array.from({length:m},(_,i)=>i));
 for(let i=0;i<n;i++)for(let a of perm(Array.from({length:n},(_,j)=>j).filter(j=>j!==i)))for(let b of BP){
  let mask=0;for(let j=0;j<m;j++){mask|=1<<(a[j]*m+b[j]);if(j+1<m)mask|=1<<(a[j+1]*m+b[j]);}
  for(let z=mask;;z=(z-1)&mask){banks.add(z);if(!z)break}
 }
 let sig=new Map();for(let mask of banks){let y=0n;for(let z=mask;;z=(z-1)&mask){y^=poly.get(z)||0n;if(!z)break}
  if(y===0n||y===full)continue;let key=y>(full^y)?full^y:y;if(!sig.has(key))sig.set(key,{y:key,mask,invert:y!==key});
 }return {full,B:[...sig.values()],physical:banks.size,perm};
}

const {B}=compile(5), full=(1n<<1024n)-1n;
const masks=Array.from({length:10},(_,i)=>{let z=0n;for(let j=0;j<1024;j++)if(!(j>>i&1))z|=1n<<BigInt(j);return z;});
let lin=1n;for(let i=0;i<10;i++)lin|=1n<<BigInt(1<<i);

const M=Array.from({length:5},()=>0n);
for(let j=0;j<1024;j++){let x=j,d=0;while(x){x&=x-1;d++;}if(d<=4)M[d]|=1n<<BigInt(j);}
const counts=[];
for(let d=1;d<=4;d++){
 let mask=M.slice(d).reduce((a,b)=>a|b,0n), G=new Map();
 for(const z of B){let x=z.y;for(let i=0;i<10;i++)x^=(x&masks[i])<<BigInt(1<<i);const k=x&mask;G.set(k,1+(G.get(k)??0));}
 const h={};for(const n of G.values())h[n]=1+(h[n]??0);counts.push([d,G.size,h]);
}
return counts;
})());
console.log((()=>{

function compile(n){
 const m=n-1,N=2*n-1,C=1<<(n*(n-1)/2),full=(1n<<BigInt(C))-1n;
 let arc=Array.from({length:n},()=>Array(n).fill(0n)),b=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  let z=0n;for(let k=0;k<C;k++)if(k>>b&1)z|=1n<<BigInt(k);
  arc[i][j]=z;arc[j][i]=full^z;b++;
 }
 let poly=new Map();
 function ext(x,y,P,Q,V){if(x<n&&y<n)return [P,Q,V&arc[x][y]];
  if(x>=n&&y>=n)return [P,Q,x<y?V:0n];if(x<n)return [P|1<<(x*m+y-n),Q,V];return [P,Q|1<<(y*m+x-n),V]}
 function dfs(start,last,used,len,P,Q,V){
  if(len>=3&&(len&1)){let [p,q,v]=ext(last,start,P,Q,V);if(v)for(let z=q;;z=(z-1)&q){let k=p|z;poly.set(k,(poly.get(k)||0n)^v);if(!z)break}}
  for(let j=start+1;j<N;j++)if(!(used>>j&1)){let [p,q,v]=ext(last,j,P,Q,V);if(v)dfs(start,j,used|1<<j,len+1,p,q,v)}
 }
 for(let s=0;s<N;s++)dfs(s,s,1<<s,1,0,0,full);
 function perm(a){if(!a.length)return [[]];let r=[];for(let i=0;i<a.length;i++)for(let p of perm(a.slice(0,i).concat(a.slice(i+1))))r.push([a[i],...p]);return r}
 let banks=new Set([0]),BP=perm(Array.from({length:m},(_,i)=>i));
 for(let i=0;i<n;i++)for(let a of perm(Array.from({length:n},(_,j)=>j).filter(j=>j!==i)))for(let b of BP){
  let mask=0;for(let j=0;j<m;j++){mask|=1<<(a[j]*m+b[j]);if(j+1<m)mask|=1<<(a[j+1]*m+b[j]);}
  for(let z=mask;;z=(z-1)&mask){banks.add(z);if(!z)break}
 }
 let sig=new Map();for(let mask of banks){let y=0n;for(let z=mask;;z=(z-1)&mask){y^=poly.get(z)||0n;if(!z)break}
  if(y===0n||y===full)continue;let key=y>(full^y)?full^y:y;if(!sig.has(key))sig.set(key,{y:key,mask,invert:y!==key});
 }return {full,B:[...sig.values()],physical:banks.size,perm};
}

const {B}=compile(5), full=(1n<<1024n)-1n;
const masks=Array.from({length:10},(_,i)=>{let z=0n;for(let j=0;j<1024;j++)if(!(j>>i&1))z|=1n<<BigInt(j);return z;});
let lin=1n;for(let i=0;i<10;i++)lin|=1n<<BigInt(1<<i);

const edges=Array.from({length:5},()=>Array(5));let e=0;for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)edges[i][j]=edges[j][i]=e++;
const pp=compile(5).perm([0,1,2,3,4]).filter(p=>p[0]<p[4]).map(p=>[p[0],p[4],p.slice(1).reduce((u,v,i)=>u|1<<edges[p[i]][v],0)]);
const meta=new Set(); let ck=0;
for(const z of B){
 let x=z.y;for(let i=0;i<10;i++)x^=(x&masks[i])<<BigInt(1<<i);
 const bit=(i,a)=>z.mask>>(4*i+a)&1;
 let signature=0,d=0;
 for(let i=0;i<5;i++)for(let j=i+1;j<5;j++){
  let y=1;
  for(let a=0;a<4;a++)for(let b=a+1;b<=Math.min(a+2,3);b++)y^=(bit(i,a)&(1^bit(j,b)))^(bit(j,a)&(1^bit(i,b)));
  signature|=y<<d++;
  for(const [u,v,h] of pp)if(u===i&&v===j){if(y!==Number((x>>BigInt(h))&1n))throw Error("formula");ck++}
 }
 meta.add(signature);
}
return [ck,meta.size];
})());
```
