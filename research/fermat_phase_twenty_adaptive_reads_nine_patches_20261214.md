# Fermat phase: 20 adaptive reads via nine named exceptions

**Exact finite result.** The phase n modulo 20,160 can be recovered with one wrong binary slot reply in at most **20 adaptive reads**. The general transcript-volume lower bound from [the 21-read baseline](https://github.com/eliottcassidy2000/math/blob/77c01f35da0a46a8fcdbdbe001fba98393bc10da/research/fermat_phase_adaptive_one_error_and_local_puncture_rigidity_20261214.md) remains 19. The fixed-bank size is not reduced. This protocol starts from the 31-slot inventory but can request one extra raw slot on an exceptional branch.

Use the same state: Z for words with no inconsistent answer and O for words with one. For the first twelve reads, choose among unused inventory slots by minimizing the maximum weight of the two child states, with zero-error weight 21−depth and one-error weight 1; use the earliest slot to break ties. This gives 4,096 nonterminal transcripts. With eight reads left, exhaust the remaining inventory choices using the necessary test `(r+1)|Z|+|O| <= 2^r` at a state with r reads left. Conditional on the prescribed first twelve reads, 4,087 transcripts have a feasible continuation within eight using only the inventory. The other nine have none in that budget using only the remaining inventory.

For the nine exceptional transcripts, the following single new read leaves seven reads on either child; exact endgame search then succeeds using the unused original slots. Bits below are replies, not phase digits.

| Prefix | Prime | Zero-based raw slot |
|---|---:|---:|
| 000000100011 | 2521 | 87 |
| 000000110000 | 2521 | 14 |
| 000000111101 | 274177 | 5140 |
| 000100101000 | 2521 | 40 |
| 000101010110 | 2521 | 20 |
| 001110101001 | 2521 | 61 |
| 001110111111 | 2521 | 190 |
| 001111001101 | 2521 | 16 |
| 001111111110 | 2521 | 29 |

At each nonterminal state the endgame tries every unused slot passing the volume screen and accepts a slot only if both viable reply branches can be solved. The ordinary endgame and the patched endgame both stop only when at most one candidate remains. Thus this is a finite decision-tree certificate at depth 20, not a claim that a 20-slot fixed bank exists or that the optimal adaptive depth is 20.

The transfer parallels the [adaptive tournament endpoint-fault test](https://github.com/eliottcassidy2000/math/blob/1f0b14377aef44453e1610abb91c94a95929fd05/research/hadamard_tournament_prime_flip_adaptive_endpoint_faults_20261214.md) in isolating exceptional decision states, but the present fault is one reply, not one physical endpoint. Exact branch identities let us tolerate the small number of bad projections without paying for a new slot globally. This is phase recovery, not primality.

## Exact JavaScript replay

```js
function sqpow(a,n,p){let z=1%p;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)z=z*a%p;return z;}
function board(p,o,n){
 const a=sqpow(2,sqpow(2,n-1,o),p),C=sqpow(2,2*n+3,p);
 return [a,C];
}
function bits(p,o,n,S){
 const [a,C]=board(p,o,n),F=(a*a+1)%p,r=new Uint32Array(Math.ceil(p/32));
 for(let k=0,x=(a+1)%p;k<p;k++,x=(x+C)%p)if(S[(x*x%p-F+p)%p])r[k>>5]|=1<<(k%32);
 return r;
}
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}

function dist(p,o,L,Q){
 const sq=new Uint8Array(p);for(let x=0;x<p;x++)sq[x*x%p]=1;
 const word=[];
 for(let t=0;t<L;t++){
  const [a,C]=board(p,o,8+t),F=(a*a+1)%p;
  word.push(Q.reduce((w,k,i)=>{const z=(a+1+C*k)%p;return w|(sq[((z*z%p-F)+p)%p]<<i);},0));
 }
 const D=Array.from({length:4},()=>Array(4).fill(Infinity));
 for(let j=0;j<L;j++)for(let i=0;i<j;i++){
  const x=i%4,y=j%4;D[x][y]=D[y][x]=Math.min(D[x][y],pop(word[i]^word[j]));
 }
 return D;
}
const A=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961],B=[230600,211838,113579,173483,50230,213198,267043,42555,155399,94949];
function words(p,o,L,Q){
 const sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
 return Array.from({length:L},(_,i)=>{const[a,C]=board(p,o,i+8),F=(a*a+1)%p;return Q.reduce((z,k,j)=>{const x=(a+1+C*k)%p;return z|(sq[(x*x%p-F+p)%p]<<j);},0);});
}
const w1=words(2521,1260,1260,A),w2=words(274177,128,64,B),W=[];
for(let i=0;i<w1.length;i++)for(let j=i%4;j<w2.length;j+=4)W.push(w1[i]|w2[j]<<A.length);
if(W.length!==20160||new Set(W).size!==W.length)throw Error("CRT");

const PH=new Map();
for(let i=0;i<w1.length;i++)for(let j=i%4;j<w2.length;j+=4)PH.set(w1[i]|w2[j]<<A.length,[i,j]);
const data=[[2521,1260,1260,A],[274177,128,64,B]].map(([p,o,L,bank])=>{
 const sq=new Uint8Array(p);for(let x=0;x<p;x++)sq[x*x%p]=1;
 return {p,bank,Z:Array.from({length:L},(_,i)=>{const[a,C]=board(p,o,i+8),F=(a*a+1)%p;return [a,C,F];}),sq};
});
const PATCH={
"000000100011":[0,87],"000000110000":[0,14],"000000111101":[1,5140],
"000100101000":[0,40],"000101010110":[0,20],"001110101001":[0,61],
"001110111111":[0,190],"001111001101":[0,16],"001111111110":[0,29]};
function rawChild(Z,O,j,k){
 const {p,Z:U,sq}=data[j];
 const bit=w=>{const[a,C,F]=U[PH.get(w)[j]],v=(a+1+C*k)%p;return sq[(v*v%p-F+p)%p];};
 const A=[],B=[],C=[],D=[];
 for(const w of Z){if(bit(w)){C.push(w);B.push(w);}else{A.push(w);D.push(w);}}
 for(const w of O)(bit(w)?D:B).push(w);
 return [[A,B],[C,D]];
}

function attempt(H,target,cut,tie){
let nodes=0,solves=0,failed=0,patched=[],max=0,heavy=0,worst=0,hard=null;
function child(Z,O,b){const A=[],B=[],C=[],D=[];for(const x of Z){if(x&b){C.push(x);B.push(x);}else{A.push(x);D.push(x);}}for(const x of O)(x&b?D:B).push(x);return [[A,B],[C,D]];}
const cap=(Z,O,r)=>(r+1)*Z.length+O.length<=(1<<r);
function cand(Z,O,mask,r){
 const C=[];
 for(let m=mask;m;m&=m-1){
   const c=31-Math.clz32(m&-m),b=1<<c;let z=0,o=0;
   for(const x of Z)z+=+(!!(x&b));for(const x of O)o+=+(!!(x&b));
   const l=(r-1)*(Z.length-z)+z+(O.length-o),h=(r-1)*z+(Z.length-z)+o;
   const v=Math.max(l,h),t=tie===1?Math.abs(2*z-Z.length):tie===2?Math.abs(2*o-O.length):c;
   C.push([v,t,b,l,h]);
 }
 C.sort((a,b)=>a[0]-b[0]||a[1]-b[1]||a[2]-b[2]);
 return C;
}
function go(Z,O,mask,d){
 if(Z.length+O.length<=1){max=Math.max(max,d);return true;}
 const r=target-d;
 nodes++;
 if(!cap(Z,O,r)||r===0)return false;
 for(const [v,t,b,l,h] of cand(Z,O,mask,r+1)){
   if(Math.max(l,h)>1<<(r-1))break;
   const c=child(Z,O,b);
   if(go(...c[l<h?1:0],mask^b,d+1)&&go(...c[l<h?0:1],mask^b,d+1))return true;
 }
 return false;
}
function scan(Z,O,mask,d,path){
 if(Z.length+O.length<=1)return;
 if(d===cut){
   solves++;
   if(!cap(Z,O,target-d)){heavy++;worst=Math.max(worst,(target-d+1)*Z.length+O.length);}
   else if(!go(Z,O,mask,d)){let ok=false;for(const [j,k] of PATCH[path]?[PATCH[path]]:[]){const [a,b]=rawChild(Z,O,j,k);if(go(...a,mask,d+1)&&go(...b,mask,d+1)){patched.push([path,j,k]);ok=true;break;}}if(!ok){failed++;if(!hard)hard={path,z:Z.length,o:O.length};}}
   return;
 }
 const b=cand(Z,O,mask,Math.max(2,H-d))[0][2],c=child(Z,O,b);
 scan(...c[0],mask^b,d+1,path+"0");scan(...c[1],mask^b,d+1,path+"1");
}
scan(W,[],0x7fffffff,0,"");
return {H,target,cut,tie,nodes,solves,failed,heavy,worst,hard,max,patched};
}
const out=attempt(22,20,12,0);if(out.max!==20||out.failed||out.heavy||out.patched.length!==9||out.solves!==4096)throw Error(JSON.stringify(out));console.log(out);
```
