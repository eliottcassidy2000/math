# Two further local obstructions to a balanced 32-probe sibling bank

For the two-error factor-vote problem on 22 labels, a 32-probe bank is a binary $[32,22,\ge5]$ code containing all ones. See [Riemann's bracket](https://github.com/eliottcassidy2000/math/commit/cec9bdeb64f077c80c9c7fc337af435f29f0e9ee) and [Hadamard's puncture and Gold obstructions](https://github.com/eliottcassidy2000/math/commit/582c94c907777d1a9dc4e5160ce2fec98f385aeb). Here are two more exact local exclusions. The global **32-or-33 bracket remains open**.

## A 33-cap whose sum belongs to it

In $\mathbb F_2^{10}$ a Sidon set has no four distinct points of sum zero. To a candidate balanced bank's parity-check columns adjoin 0. This gives a 33-cap whose total sum is a point of the cap (namely 0). Conversely translate such a 33-cap by its total sum and drop 0. The remaining columns are sum-free Sidon and sum to zero. Their linear rank must be 10: otherwise the 528 distinct nonzero sums from one or two columns would fit in at most 511 nonzero vectors. Thus the condition on the total sum is equivalent to the original code problem, and is invariant under affine changes of the 33-cap.

Take the 34-cap obtained by adjoining 0 to Chen's 33 check columns. Its sum is zero, so simply deleting any point leaves a 33-cap whose sum is precisely the point deleted. The stronger result is that **no 33-cap obtained using insertions and at most six deletions exists at all**, balanced or otherwise. In particular every balanced 33-cap differs by at least seven deletions and six insertions from this cap or any affine image of it.

For a fixed outside point its old forbidden triples are disjoint: a shared endpoint would give two equal pair sums. The outside histogram for 4,5,6,7,8,9 triples is 44,253,418,176,88,11. Thus fewer than four deletions cannot permit an insertion. At deletion size $k=4,5,6$, enumerate by taking one endpoint from each forbidden triple of an outside point, then fill out the deletion set to size $k$. This lists all deletion sets permitting that point, allowing duplicate list constructions. For each deletion set with at least $k-1$ individually permitted points, try $k-1$ of them and check all pair sums of the resulting 33 points. The exact numbers of full checks are **0, 1661, 848496**, with no surviving cap. At four deletions there are never even three individually viable new points.

## Nonlinear checksum bits do not fix this Gold two-layer family

Use the 10-bit space with coordinates $(x,y,h,i)$ where $x,y\in\mathbb F_{16}$ and $h,i\in\mathbb F_2$. Consider the union of the two 16-layers
$$(x,x^3,h_0(x),0),\qquad (x,x^3+Lx,h_1(x),1),$$
with arbitrary binary linear $L$, and now allow **arbitrary nonlinear** $h_0,h_1$. Exactly 6,912 of the 65,536 linear $L$ admit checksum functions making the union Sidon. **None** admit a zero-sum union with a legal translate to a balanced bank.

Indeed pairs with the same base coordinates and layer difference can cause a collision only between the two within-layer pair lists: equality between two cross-layer pairs is equivalent to that same collision by re-pairing. For a fixed nonzero difference $u$ the Gold derivative gives at most one unordered pair for each second-coordinate sum. For each overlap of the two pair lists the corresponding four checksum bits must XOR to one. This is a binary linear system in 32 unknowns.

A translate is legal exactly when its translation point is neither a site nor a sum of three distinct sites. Swapping layers and shearing the second coordinate by $Lx$ lets us take the translation point in layer 0. Simultaneous translation in the first coordinate preserves the family up to a common affine output shear and layer-dependent additive constants, so we can normalize its first coordinate to zero. In detail, shift the input by $a$ in both layers and add the linear part of $(x+a)^3+x^3$ to the output, then remove the constant $a^3$ and the layer-dependent constant $L(a)$ using the outer bit. Arbitrary checksum functions remain arbitrary after relabeling. Thus test just the 32 locations $(0,v,t,0)$. Triples with outer layer 0 are either entirely in layer 0 or a pair from layer 1 plus one site from layer 0. Each matching of their base coordinates gives another linear checksum row, requiring the XOR of the three bits to be $1+t$. Require $h_0(0)\ne t$ if $v=0$ to exclude a site, and require the XOR of all 32 checksum bits to be zero for balance. Exact elimination rejects every augmented system.

## Replays

The first script checks all Chen trades up to six deletions. The second checks the Gold family by bitwise linear elimination. Both are finite obstructions for the stated construction classes only.

```js
const H=[0,43,869,855,263,591,241,901,829,749,431,473,451,333,417,125,649,531,551,763,151,91,1,62,922,2,4,8,16,32,64,128,256,512];
const run=(H,L)=>{
const N=1024,n=H.length, Hset=new Set(H), masks=H.map((_,i)=>1n<<BigInt(i));
const T=Array.from({length:N},()=>[]);
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)T[H[i]^H[j]^H[k]].push([i,j,k]);
const bucket=new Map();
function register(p,r){
 const d=bucket.get(r);
 if(!d)bucket.set(r,[p]);else if(d.at(-1)!==p)d.push(p);
}
for(let p=0;p<N;p++)if(!Hset.has(p)&&T[p].length<=L){
 function extend(X,i,k){if(!k){register(p,X);return;} for(let j=i;j<n;j++)if(!(X&masks[j]))extend(X|masks[j],j+1,k-1);}
 function hit(i,x){if(i===T[p].length){extend(x,0,L-i);return;}for(const j of T[p][i])hit(i+1,x|masks[j]);}
 hit(0,0n);
}
const hist={};let tried=0,balanced=null,cap=null;
function verify(X){
 const seen=new Uint8Array(N);
 for(let i=0;i<X.length;i++)for(let j=i+1;j<X.length;j++){const x=X[i]^X[j];if(seen[x])return false;seen[x]=1;}
 return true;
}
for(const [m,S] of bucket){
 hist[S.length]=(hist[S.length]??0)+1;
 if(S.length<L-1)continue;
 const A=H.filter((_,i)=>!(m&masks[i])), dropped=H.filter((_,i)=>m&masks[i]);
 const P=[];let triedLocal=0;
 function search(j,X){
 if(X.length===L-1){const U=A.concat(X);tried++;triedLocal++;if(!verify(U))return; if(!cap)cap={dropped,added:X.slice()};const q=U.reduce((a,b)=>a^b,0);if(U.includes(q)){balanced={dropped,added:X.slice(),origin:q,word:U.filter(p=>p!==q).map(p=>p^q)};}return;}
 for(let k=j;k<S.length;k++){X.push(S[k]);search(k+1,X);X.pop();if(balanced)return;}
 }
 search(0,P);if(balanced)break;
}
return {L,buckets:bucket.size,hist,tried,cap,balanced};
};
for(const k of [4,5,6])console.log(run(H,k));
```

```js
console.log((()=>{
const mul=(a,b)=>{let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&16)a^=19;}return z};
const F=Array.from({length:16},(_,a)=>mul(a,mul(a,a)));
const cache=Array.from({length:16},()=>new Int32Array(16));
const trip=Array.from({length:16},()=>[]);
for(let x=0;x<16;x++)for(let y=x+1;y<16;y++){
 const u=x^y,v=F[x]^F[y];cache[u][v]=(1<<x)^(1<<y);
 if(y<u)trip[v^F[u]].push((1<<x)^(1<<y)^(1<<u));
}
const pop=x=>{let p=0;for(;x;x&=x-1)p^=1;return p;};
function add(A,B,h,z){while(h){const k=31-Math.clz32(h);if(!A[k]){A[k]=h;B[k]=z;return true;}h^=A[k];z^=B[k];}return !z;}
let cnt=0, kOk=0;
for(let l=0;l<65536;l++){
 const L=new Uint8Array(16);for(let u=1;u<16;u++){const i=u&-u;L[u]=L[u^i]^(l>>(4*(31-Math.clz32(i)))&15);}
 const A=new Int32Array(32), B=new Int8Array(32);let ok=true;
 for(let u=1;u<16&&ok;u++)for(let v=0;v<16;v++){const x=cache[u][v],y=cache[u][v^L[u]];if(x&&y&&!add(A,B,x^(y<<16),1)){ok=false;break;}}
 if(!ok)continue;cnt++;
 for(let v=0;v<16;v++)for(let t=0;t<2;t++){
  const Z=A.slice(),W=B.slice();let yes=add(Z,W,-1,0);if(yes&&v===0)yes=add(Z,W,1,t^1);if(!yes)continue;
  for(const m of trip[v])if(!add(Z,W,m,t^1)){yes=false;break;}
  for(let u=1;u<16&&yes;u++){const y=cache[u][v^F[u]^L[u]];if(y&&!add(Z,W,(1<<u)^(y<<16),t^1))yes=false;}
  if(!yes)continue;
  let h=0;for(let i=0;i<32;i++)if(Z[i]&&(pop(h&Z[i])^W[i]))h|=1<<i;
  const all=[];for(let x=0;x<16;x++){all.push(x|(F[x]<<4)|(h>>>x&1)<<8);all.push(x|((F[x]^L[x])<<4)|(h>>>(x+16)&1)<<8|512);}
  if(all.reduce((a,b)=>a^b,0))continue;kOk++;
  const T=all.map(x=>x^(v<<4)^(t<<8)),S=new Set(T),R=new Set();if(S.has(0))continue;
  let valid=true;
  for(let i=0;i<32&&valid;i++)for(let j=i+1;j<32;j++){const z=T[i]^T[j];if(S.has(z)||R.has(z)){valid=false;break;}R.add(z);}
  if(valid)return {cnt,l,v,t,h,T};
 }
}return {cnt,kOk};
})());
```
