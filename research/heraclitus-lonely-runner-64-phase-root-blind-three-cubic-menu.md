# A fixed three-cubic menu repairs all 64-phase 193-adic root blocks

[Hardy’s three-cubic menu](https://github.com/eliottcassidy2000/math/blob/2fbeaf347e21f4b08949c8b34cbf5aaa6a057525/research/hardy-lonely-runner-64-phase-exact-three-cubic-menu.md) is optimal at one named root and is transported when the root changes. Root transport is not needed if the menu is chosen differently: at width 64D, the single fixed menu
```
(0,D,2D), (0,D,4D), (0,5D,7D)
```
repairs every lost 193-adic block simultaneously, for every antiperiodic mask and every power-of-two D. The correcting cubic may differ by block. Three remains optimal (Hardy’s obstruction to two already holds at root 11). The smallest possible maximum span of a fixed menu of either three or four cubics is seven short steps. The result is specific to prime 193 and the signed-bank model.

## Census independently of the root label

Modulo independent translations and sign changes from shifting offsets by 32, the candidate reads are the 155 translation classes of three-element subsets of Z/32. Shifts coinciding mod 32 reduce the cubic to a signed singleton and never help at a lost block. The minimum span of a class with representative 0<a<b<32 is 32 minus the largest of the three circular gaps a,b−a,32−b. This is achieved by cutting at that largest gap. Taking arbitrary signed lifts cannot give a smaller span because a shorter spread of lifts would already give a shorter covering arc mod 32.

At root 11, form the set of exactly those three- or four-element menus for which *one common short mask* annihilates the original pair read and every cubic in the menu. Use the 16+16 residue table and one representative per signed rotation orbit from the cited calculation. There are 347,712 orbit representatives of lost short masks, and 110,773 bad triples and 865,125 bad quadruples at this root. If u is odd, reindexing the mask by u takes loss at root 11^(u^(-1)) to loss at root 11 and multiplies the shift addresses by the corresponding odd unit (using all u makes the choice of inverse immaterial). Thus take the **union of the Galois translates of each bad-menu set**, not an intersection and not a union of individually failing cubics. Shifts differing by 32 are already equivalent, so 16 dilation permutations on the classes suffice for the 32 roots. This gives:
```
menu size  bad at some root  good at all roots  shortest max span  count at shortest span
3               450037             158648              7                     142
4              3753691           19376339              7                    3629
```
For example, the class of (0,2,27) in the census translates by 5 modulo 32 to (0,5,7). The counts are over unordered sets of translation classes, without quotienting the entire menu by simultaneous dilations.

To lift, use [the unramified block decomposition at 193](https://github.com/eliottcassidy2000/math/blob/0957af58425e09926dadc5b61f5a2945b43266cb/research/heraclitus-lonely-runner-64-phase-193-depth-three-cubic-barrier.md). In any lost block all D slices fail the original pair read. Apply the fixed menu to any slice at that block’s own root; at least one read is nonzero mod 193 there, so its addressed coefficient makes that read a unit in the full block. This is why the same three shapes work at all widths, even on masks with more than one lost block. A named block, a named working read, and a fixed bank are different pieces of information.

## Exact replay

The short-mask orbit and shift tables below are adapted from Hardy’s pinned replay above. The failure hypergraphs, odd-dilation closure, and shortest-span calculation are new.

```js
const p=193, root=11, B=65536;
const mod=(x,m)=>(x%m+m)%m;
function pow(x,n,m){
 let a=BigInt(x), y=1n, M=BigInt(m);
 for(;n;n>>=1,a=a*a%M)if(n&1)y=y*a%M;
 return Number(y);
}
function weights(z,m){
 const w=[1];
 for(let j=1;j<32;j++)w.push(Number(BigInt(w.at(-1))*BigInt(z)%BigInt(m)));
 return w;
}
function target(w,m){let t=mod(w.reduce((a,b)=>a+b,0),m);return (t+(t%2)*m)/2;}
function halves(w,m){
 const a=[0];
 for(let j=0;j<16;j++)for(let i=0;i<2**j;i++)a[i+2**j]=(a[i]+w[j])%m;
 return a;
}
const same=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
function check(a,b){if(!same(a,b))throw Error(JSON.stringify([a,b]));}
function census(z,m,keep){
 const w=weights(z,m), s=target(w,m), L=halves(w.slice(0,16),m), R=halves(w.slice(16),m);
 const buckets=new Map();
 R.forEach((v,i)=>{
  if(keep){if(!buckets.has(v))buckets.set(v,[]);buckets.get(v).push(i);}
  else buckets.set(v,(buckets.get(v)??0)+1);
 });
 let n=0,masks=[];
 L.forEach((v,i)=>{
  const a=buckets.get(mod(s-v,m));
  if(a!==undefined){if(keep){n+=a.length;for(const j of a)masks.push(i+B*j);}else n+=a;}
 });
 return [n,masks];
}

const w=weights(root,p),s=target(w,p),L=halves(w.slice(0,16),p),R=halves(w.slice(16),p), bins=Array.from({length:p},()=>[]);R.forEach((v,i)=>bins[v].push(i));
function rot(x,a){if(a>=32)return ~rot(x,a-32);if(a===0)return x;return (x>>>a)|((~x)<<(32-a));}
function ev(x,a,b){x=x^rot(x,a)^rot(x,b);return (L[x&65535]+R[x>>>16])%p===s;}

const canon=(a,b)=>Math.min(...[[0,a,b],[a,0,b],[b,0,a]].map(([t,x,y])=>{
 x=(x-t+32)%32;y=(y-t+32)%32;return 32*Math.min(x,y)+Math.max(x,y);
}));
const T=[];
for(let a=1;a<32;a++)for(let b=a+1;b<32;b++)if(32*a+b===canon(a,b))T.push([a,b]);

const N=T.length,Q3=new Set(),Q4=new Set(),A=Array(32),F=[];
let reps=0,lost=0;
const key=a=>a.reduce((v,x)=>v*N+x,0);
for(let i=0;i<B;i++)for(const j of bins[mod(s-L[i],p)]){
 const x=i+B*j;lost++;
 let y=x,ok=true;
 for(let r=0;r<63;r++){y=((y<<1)|((y>>>31)^1))>>>0;if(y<x){ok=false;break;}}
 if(!ok)continue;
 reps++;for(let r=1;r<32;r++)A[r]=rot(x,r);
 F.length=0;for(let i=0;i<N;i++){const [a,b]=T[i],v=x^A[a]^A[b];if((L[v&65535]+R[v>>>16])%p===s)F.push(i);}
 for(let k=2;k<F.length;k++)for(let j=1;j<k;j++)for(let i=0;i<j;i++){
   Q3.add(key([F[i],F[j],F[k]]));
   for(let l=k+1;l<F.length;l++)Q4.add(key([F[i],F[j],F[k],F[l]]));
 }
}
check([N,reps,lost],[155,347712,22253568]); 
const index=new Map(T.map(([a,b],i)=>[32*a+b,i]));
const maps=Array.from({length:16},(_,i)=>T.map(([a,b])=>index.get(canon((a*(2*i+1))%32,(b*(2*i+1))%32))));
function closure(Q,k){
 const lost=new Set();
 for(let code of Q){
    const z=Array(k);for(let i=k-1;i>=0;i--){z[i]=code%N;code=(code-z[i])/N;}
    for(const M of maps)lost.add(key(z.map(x=>M[x]).sort((a,b)=>a-b)));
 }
 return lost;
}
const bad3=closure(Q3,3), bad4=closure(Q4,4);
const span=T.map(([a,b])=>32-Math.max(a,b-a,32-b));
function counts(k,Q){
 let n=0,min=Infinity,example=null,countMin=0;
 const loop=(P,last,K)=>{
   if(P.length===k){
      if(Q.has(K))return;
      n++;
      const z=Math.max(...P.map(i=>span[i]));
      if(z<min){min=z;example=P.map(i=>T[i]);countMin=1;}else if(z===min)countMin++;
      return;
   }
   for(let i=last+1;i<=N-(k-P.length);i++){P.push(i);loop(P,i,K*N+i);P.pop();}
 };
 loop([],-1,0);return {n,min,example,countMin};
}
check([Q3.size,Q4.size,bad3.size,bad4.size],[110773,865125,450037,3753691]);
check(counts(3,bad3),{n:158648,min:7,example:[[1,2],[1,4],[2,27]],countMin:142});
check(counts(4,bad4),{n:19376339,min:7,example:[[1,2],[1,3],[1,4],[2,7]],countMin:3629});
console.log("verified");
```
