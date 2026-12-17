# Free-terminal Mondrian census: one parity after the eleventh bit

Keep the two named contact graphs, four odd widths, six odd normalized heights, and the area of 2-adic valuation eight. Release both outer coordinate differences. [Littlewood's calculation](https://github.com/eliottcassidy2000/math/blob/32ba8cce0abd6b0c31fea2d2668d23384e4abb44/research/littlewood-mondrian-free-boundary-rival-valuation-census.md) excluded the original marked rival in this model. The full answer is: **38 valuation words in four parity profiles modulo 1024; one word in one profile modulo 2048**, the published ones.

| Odd width support | Odd normalized height support | words at 1024 | words at 2048 |
|---|---|---:|---:|
| 8,9,11,13 | 2,3,15,16,21,24 | 24 | 0 |
| 8,9,11,13 | 1,2,3,20,23,24 | 1 | 0 |
| 11,12,14,18 | 2,3,15,16,21,24 | 12 | 0 |
| 11,12,14,18 | 1,2,3,20,23,24 | 1 | 1 |

This is exhaustive among the stated odd-side counts; arbitrary counts, new graphs, and positive integral equal-area realizations are separate questions.

## Method and the exact terminal image

Fix the two source potentials at zero. Enumerate parity cuts of the given edge sizes. A width cut is a flow in the height graph, and conversely (the named duality from the [first-bit census](https://github.com/eliottcassidy2000/abstract-structures/blob/53d0383b7f57aa1821f61af196c9949e9852c7c6/research/mondrian-24-two-axis-parity-sieve-and-sharp-reads.md)). Checking the endpoint-incident cut bits gives 22 width cuts and 44 height cuts. Demand disjointness since the area is even. Both terminals cannot be odd: discrete summation by parts gives sum of tile products = WH. There are 475 pairs: 195 with even/even terminals, 192 odd/even, 88 even/odd.

A valuation word specifies the first differing bit on each of two directed edges. The first extra bit of a normalized odd difference at valuation k is the XOR of its two level-(k+1) bits and the source level-k bit. The product criterion mod 4 on odd units is equality of those extra bits. Each assigned tile therefore contributes only linear equations, so inconsistent partial valuation words can be pruned. This gives 11,886 recursive nodes after the initial screens, and exactly the 38 words above.

At mod 8 every odd unit is its own inverse. Thus the next area equation is *linear in the normalized odd differences*: y=Cx mod 8 for odd target unit C. For a fixed valuation word, choose a maximum spanning tree on each axis, edge weights being valuations. Independently changing the potential across a tree edge of valuation k by 2^(k+1) preserves every exact valuation: every edge crossing the induced tree cut has valuation ≤k. Conversely the tree edges freely parameterize all solutions with those valuations. After dividing each linear odd-unit equation by 2, the remaining system is over Z/4, solved with odd pivots, then even residual equations over F₂. The result at a given modulus is independent of odd C: scale the entire height axis by an odd unit to pass between values of C.

The one surviving word has **2^93 coordinate assignments** for C=5 modulo 2048. In the Z/4 system the odd rank is 16 and the residual even rank is 5; the high tree digits supply the other factors. Its exact terminal image is
```
W ≡ 256 (mod 512),   H ≡ 0 (mod 8)      mod 2048.
```
The width path through tiles 1,2,3 consists of three exact-valuation-eight edges, so W/256 is odd. The identity WH=24A then forces H divisible by eight. Conversely scale widths by any odd unit and heights by its inverse to obtain any of the four allowed W residues from the published witness. Adding 8 to every non-source height changes only tiles 1,2,3, whose width valuations are eight; hence the area equations remain valid mod 2048 and H can reach every allowed residue. The affine tree-coordinate map and this onto image give exactly **2^83 assignments per terminal pair**, recovering the [pinned-boundary count](https://github.com/eliottcassidy2000/math/blob/211431ac07f1cd60ff1af36d1c3b4f3970787ee5/research/mondrian-24-eleventh-bit-four-tile-obstruction.md).


### Earlier free-terminal checkpoint

At modulus 512, eight parity profiles have 42,052 valuation words. All eight already force both terminal lengths even. For this check rerun the same valuation DFS with `ok()` replaced by the two graph seed/colorability tests at levels 0 through 8, and count all leaves without the mod-8 screen. The exact profile totals are:

| Odd widths | Odd normalized heights | mod-512 words | mod-1024 words |
|---|---|---:|---:|
| 7,8,10,12 | 1,2,14,15,16,21 | 15435 | 0 |
| 7,8,10,12 | 1,2,14,15,20,23 | 15435 | 24 |
| 7,8,10,12 | 1,2,14,18,19,23 | 5145 | 0 |
| 7,8,10,12 | 1,2,19,22,23 | 441 | 1 |
| 10,11,13,17 | 1,2,14,15,16,21 | 1225 | 0 |
| 10,11,13,17 | 1,2,14,15,20,23 | 2793 | 12 |
| 10,11,13,17 | 1,2,14,18,19,23 | 1421 | 0 |
| 10,11,13,17 | 1,2,19,22,23 | 157 | 1 |

## Replay

~~~js
const E=[[[0,1],[1,2],[2,13],[2,4],[4,13],[4,5],[5,13],[5,7],[7,12],[12,13],[7,11],[11,12],[7,10],[10,11],[1,3],[3,9],[9,10],[11,13],[3,6],[6,8],[8,9],[10,13],[0,6],[8,13]],[[0,10],[0,6],[0,1],[1,6],[1,2],[2,6],[2,3],[3,6],[3,4],[3,7],[4,5],[4,7],[5,6],[5,9],[6,10],[6,8],[6,11],[7,9],[8,10],[8,12],[8,11],[9,11],[10,12],[11,12]]], N=[14,13];
function seed(E,n,k){
 const v=new Int16Array(n);
 for(let b=0;b<=8;b++){const a=Array.from({length:n},()=>[]);for(let i=0;i<24;i++)if(k[i]>=b){let [u,z]=E[i],f=+(k[i]===b);a[u].push([z,f]);a[z].push([u,f]);}
 const u=Array(n).fill(-1);for(let j=0;j<n;j++)if(u[j]<0){u[j]=0;let q=[j];for(let l=0;l<q.length;l++)for(let [s,f] of a[q[l]]){let x=u[q[l]]^f;if(u[s]<0){u[s]=x;q.push(s)}else if(x!==u[s])return null;}}
 for(let j=0;j<n;j++)v[j]|=u[j]<<b;
 }return v;}
function tree(E,n,k){
 const p=Array.from({length:n},(_,i)=>i),root=x=>p[x]===x?x:p[x]=root(p[x]),T=[];
 for(let j of k.map((_,i)=>i).sort((a,b)=>k[b]-k[a])){let [u,v]=E[j],a=root(u),b=root(v);if(a===b)continue;p[a]=b;T.push(j);}
 let ans=[];for(let j of T){const reached=new Set([0]),q=[0];for(let i=0;i<q.length;i++)for(let e of T)if(j!==e&&E[e].includes(q[i])){let s=E[e].find(x=>x!==q[i]);if(!reached.has(s)){reached.add(s);q.push(s);}}
 ans.push([k[j],Array.from({length:n},(_,i)=>reached.has(i)?0:1<<k[j])]);}return ans;}
function exact(w,C=5){
 let h=w.map(k=>8-k),X=seed(E[0],N[0],w),Y=seed(E[1],N[1],h),T=[tree(E[0],N[0],w),tree(E[1],N[1],h)],n=25;
 if(!X||!Y)throw "word";
 let A=E[0].map(([a,b],i)=>{let [c,d]=E[1][i],x=(X[b]-X[a])/(1<<w[i]),y=(Y[d]-Y[c])/(1<<h[i]);return [...T[0].map(([v,z])=>-C*(z[b]-z[a])/(1<<w[i])),...T[1].map(([v,z])=>(z[d]-z[c])/(1<<h[i])),(C*x-y)/2].map(x=>x&3);});
 let r=0;for(let j=0;j<n;j++){let l=A.findIndex((z,i)=>i>=r&&(z[j]&1));if(l<0)continue;[A[l],A[r]]=[A[r],A[l]];
 let a=A[r];for(let i=r+1;i<A.length;i++){let f=A[i][j]*a[j]&3;if(f)A[i]=A[i].map((x,c)=>(x-f*a[c])&3)}r++;}
 const B=new Map();for(let a of A.slice(r)){if(a.slice(0,n).some(x=>x&1))throw "odd";
 let x=a.slice(0,n).reduce((s,k,c)=>s|((k>>1)<<c),0),y=a[n];if(y&1)return null;
 while(x){let k=x&-x;if(!B.has(k)){B.set(k,[x,y]);break;}let [z,t]=B.get(k);x^=z;y^=t;}
 if(!x&&y)return null;}
 return {r,R:B.size,power:T.flat().reduce((a,b)=>a+8-b[0],0)+2*(25-r)-B.size};
}
const P=[[],[]], pop=x=>{let s=0;while(x){s++;x&=x-1;}return s;};
for(let s=0;s<2;s++)for(let x=0;x<1<<(N[s]-1);x++){
 const z=x<<1, mask=E[s].reduce((m,[a,b],i)=>m|((((z>>a)^(z>>b))&1)<<i),0);
 if(pop(mask)!==(s===0?4:6))continue;
 const t=z>>(N[s]-1),u=E[1-s].reduce((m,[a,b],i)=>m^((mask>>i&1)?(1<<a)^(1<<b):0),0);
 if(u!==(t===0?0:1|(1<<(N[1-s]-1))))throw Error("dual cut flow");
 P[s].push([mask,t]);
}
const pairs=P[0].flatMap(([w,x])=>P[1].filter(([h,y])=>!(w&h)&&!(x&y)).map(([h,y])=>[w,h]));
const v=new Int8Array(24),bit=[14,13].map((n,s)=>Array.from({length:n},(_,i)=>Array.from({length:10},(_,j)=>i===0?0n:1n<<BigInt((s?130:0)+(i-1)*10+j+1))));
const row=[0,1].map(s=>Array.from({length:24},(_,j)=>Array.from({length:9},(_,k)=>{let [a,b]=E[s][j].map(z=>bit[s][z]);return [Array.from({length:k+1},(_,u)=>a[u]^b[u]^BigInt(u===k)),a[k+1]^b[k+1]^a[k]]})));
const packed=Array.from({length:24},(_,j)=>Array.from({length:9},(_,k)=>[...row[0][j][k][0],...row[1][j][8-k][0],row[0][j][k][1]^row[1][j][8-k][1]]));
function ok(){
 const B=new Array(251);
 for(let i=0;i<24;i++)if(v[i]>=0)for(let x of packed[i][v[i]]){
  while(x>1n){const j=x.toString(2).length-1;if(B[j]===undefined){B[j]=x;break;}x^=B[j];}
  if(x===1n)return false;
 }
 return true;
}
const ans=new Map;let nodes=0;
for(let [w,h] of pairs){
 for(let i=0;i<24;i++)v[i]=(w>>i&1)?0:(h>>i&1)?8:-1;
 if(!ok())continue;
 function walk(){
  nodes++;let e=-1,u=[];
  for(let i=0;i<24;i++)if(v[i]<0){
   const q=[];for(let k=1;k<8;k++){v[i]=k;if(ok())q.push(k);}v[i]=-1;
   if(!q.length)return;
   if(e<0||q.length<u.length){e=i;u=q;if(u.length===1)break;}
  }
  if(e<0){
   const key=[w,h].join(","), rec=ans.get(key)??[0,0,0], b=exact(Array.from(v),5);
   rec[0]++;if(b){rec[1]++;rec[2]=b.power;}ans.set(key,rec);return;
  }
  for(const k of u){v[e]=k;walk();}v[e]=-1;
 }
 walk();
}
const expected={"5504,9486342":[24,0,0],"5504,13107207":[1,0,0],"142336,9486342":[12,0,0],"142336,13107207":[1,1,93]};
if(pairs.length!==475||nodes!==11886||ans.size!==4)throw Error("sizes");
for(let [k,v] of ans)if(v.join()!==expected[k].join())throw Error("fiber counts");
~~~
