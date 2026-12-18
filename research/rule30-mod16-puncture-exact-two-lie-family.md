# Exact two-lie punctures by residue classes modulo 16

In the 64-read dyadic parent, require that the omitted coordinate indices form entire residue classes modulo 16. Correcting two lies allows omitting at most **four** classes, hence 48 reads is optimal in this family. The [mod-four puncture](rule30-dyadic-48-fixed-offsets-two-lies.md) is one of **three** cyclic types. Canonical representatives are
```
{0,4,8,12},  {0,4,7,10},  {0,7,10,12}.
```
Their rooted rotations give precisely nine sets containing zero. None of the resulting 48-read banks admits even one additional off-pattern puncture while maintaining distance five. Off-grid insertions and different residue periods are not ruled out.

**Reproducible census.** For each normalized parent phase pair (first phase less than 1024, second phase larger), count disagreements in each of the 16 residue classes in the 64-bit parent mask. Since common phase translation rotates the mask, do the check for every rotation of these 16 numbers. At parent distance d, the sum of the omitted classes cannot exceed d−5. There are C(15,3)=455 rooted four-class candidates; the successive numbers surviving the distance levels 8,9,…,20 are
```
97,49,13,13,13,13,13,13,9,9,9,9,9.
```
At distance ≥21 deleting 16 reads preserves at least five; those masks may be ignored. For the C(15,4) rooted five-class candidates, 20 survive level 8, zero survive level 9. All larger class sets contain a failing five-class set, by monotonicity of deleting reads. For each surviving four-class pattern, each of the 12 retained residue classes occurs in the retained part of at least one distance-five mask: a check of the parent pairs with original d≤13 already supplies witnesses for all these classes. Translation by 16 grid steps moves that tight comparison through every physical coordinate with the same residue class, proving the additional puncture obstruction.

~~~js
const N=131072,S=1024,W=new Uint8Array(N),L=new Uint32Array(N),R=new Uint32Array(N);
let x=1n;
for(let t=0;t<N;t++){W[t]=Number(x>>41n&1n);x=(x^((x<<1n)|(x<<2n)))&((1n<<42n)-1n);}
for(let i=0;i<N;i++)for(let j=0;j<64;j++)if(W[(i+S*j)&(N-1)])(j<32?L:R)[i]|=1<<(j&31);
function pop(x){x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24;}
const F=Array.from({length:21},()=>new Map());
for(let a=0;a<S;a++)for(let b=a+1;b<N;b++){
 const p=L[a]^L[b],q=R[a]^R[b];let d=pop(p);if(d>20)continue;d+=pop(q);
 if(d<8)throw Error("parent");if(d>20)continue;
 let k=p+","+q;
 if(!F[d].has(k)){const v=new Uint8Array(16);
  for(let j=0;j<64;j++)v[j&15]+=((j<32?p:q)>>>(j&31))&1;
  F[d].set(k,v);
 }
}
function bank(size,stop){
 let A=[],trace=[];
 function add(P,i){
  if(P.length===size){A.push(P);return;}
  for(let j=i;j<=16-(size-P.length);j++)add(P.concat(j),j+1);
 }
 add([0],1);
 for(let d=8;d<=stop;d++){
  for(const v of F[d].values()){
   for(let i=A.length-1;i>=0;i--){
    let good=true;
    for(let s=0;s<16;s++)if(A[i].reduce((t,j)=>t+v[(j+s)&15],0)>d-5){good=false;break;}
    if(!good){A[i]=A.at(-1);A.pop();}
   }
   if(!A.length)break;
  }
  trace.push(A.length);
 }
 return {A,trace};
}
const u=bank(4,20),v=bank(5,9);
if(u.trace.join(",")!=="97,49,13,13,13,13,13,13,9,9,9,9,9"||v.trace.join(",")!=="20,0")throw Error("census");
for(const P of u.A){
 const hit=new Uint8Array(16);
 for(let d=8;d<=13;d++)for(const v of F[d].values())for(let s=0;s<16;s++)
  if(P.reduce((t,j)=>t+v[(j+s)&15],0)===d-5)for(let j=0;j<16;j++)
   if(!P.includes(j)&&v[(j+s)&15])hit[j]=1;
 for(let j=0;j<16;j++)if(!P.includes(j)&&!hit[j])throw Error("not critical");
}
~~~

This is a classification within one dyadic construction family, not a universal fixed-bank optimality claim.
