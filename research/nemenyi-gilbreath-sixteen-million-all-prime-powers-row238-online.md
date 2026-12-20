# Row 238 is sharp online even with arbitrary prime powers

Start at 3 and retain only the coarse two-choice half-gap bands of the first **16,777,216** actual half-gaps. A candidate position is allowed if it is an odd prime or a proper odd prime power, with no requirement that composite positions have the same base. Then **every arrived prefix is binary at row 238 as soon as that row exists**. The final position is forced to **310,248,343**, with no endpoint supplied. This extends the [eight-million all-powers certificate](https://github.com/eliottcassidy2000/math/blob/9fa4e53a97c2ba71090e1215384f19adb7c8396b/research/nemenyi-row174-all-prime-powers-zero-delay.md). The sharpness witness at append 10,655,498 is an actual gap history and agrees with [the independently checked actual row-238 threshold](https://github.com/eliottcassidy2000/math/blob/a5edeb9ec85fbb94cb7ed8d2145299e7eeaeb477/research/weil-gilbreath-sixteen-million-actual-sharp-row238.md).

## Shrinking the diagonal exactly

For each live path, retain its absolute position and its right-ending difference diagonal only through its last **nonbinary** entry. All higher available entries are binary, so each is recovered from its named Pascal XOR of the common raw band parities. The suffix is omitted only after establishing its binarity; this is not a heuristic cutoff.

When appending a gap, compute the new diagonal using the old one. Continue until the old stored part has been read and the latest new entry is binary, or until all available orders have been computed. If the algorithm stops before the final order available at this append, the next entry has two binary parents, one from the old omitted suffix and one from the current binary cell. Induction gives binarity for the whole omitted new suffix. Truncate back to the last new nonbinary entry. Two paths with the same absolute position and identical retained diagonals have identical available diagonals, since the omitted parity values are common. They can therefore merge. No history is pruned using a future band.

The forward evolution peaks at just **four** live states. It takes **412,550,961** explicit diagonal entries, including each appended source entry, and **20,565,446** evaluations of a missing binary parent. The greatest nonbinary order is **237**, with value 2 on the new right edge at append **10,655,498**, position **191,913,703**. Checking only the new rightmost row-238 cell at each append suffices because earlier cells have already been checked against all histories that could reach their own layer.

This proof does not use the old eight-prime panel and is not a sparse erasure certificate. In particular arbitrary two-prime erasures can admit non-prime-power composites and are not covered. No conclusion about a uniform depth for longer tapes or about infinite Gilbreath follows.

## Replay
```js
function primePowerTape(N=16777216){
 const limit=390000000,S=new Uint8Array((limit>>1)+1),raw=new Uint8Array(N),P=new Int32Array(N+1);
 let j=0,prev=0;
 for(let p=3;p<limit;p+=2)if(!S[p>>1]){
   if(p*p<limit)for(let z=p*p;z<limit;z+=2*p)S[z>>1]=1;
   if(j<=N){P[j]=p;if(j){const g=(p-prev)/2;if(g>255)throw Error('gap overflow');raw[j-1]=g;}prev=p;j++;}
 }
 if(j!==N+1||P[N]+4*N>=limit)throw Error("fixture");
 for(let p=3;p*p<limit;p+=2)if(!S[p>>1])for(let z=p*p;z<limit;z*=p)S[z>>1]=2;
 return {N,S,raw,P};
}

function directShort(F,cut){
 const {N,S,raw,P}=F,C=64,L=512,counts=[];
 let B=Array.from({length:C},()=>new Uint8Array(L)),A=B.map(()=>new Uint8Array(L)),pos=new Int32Array(C),np=new Int32Array(C),len=new Uint16Array(C),nl=new Uint16Array(C),m=1;
 pos[0]=3;let maxDepth=-1,maxWitness=null,peak=1,firstFail=null,requests=0,parities=0,lastNZ=-1;
 const parity=(j,r)=>{let x=0;for(let s=r;;s=(s-1)&r){x^=raw[j-s]&1;if(!s)return x;}};
 for(let j=0;j<N;j++){
  const x=raw[j],l=x<3?x:3+4*((x-3)>>2)+((x-3)&1),h=x<3?l:l+2;
  let k=0,hot=-1;
  for(let i=0;i<m;i++){
   for(let z=0;z<(h===l?1:2);z++){
    const g=z?h:l,p=pos[i]+2*g;if(S[p>>1]===1)continue;
    const a=A[k],b=B[i],bLen=len[i];let v=g,t=g>1?0:-1,r=1;a[0]=v;
    for(;r<=j&&(r<=bLen||v>1);r++){
     const q=r<=bLen?b[r-1]:parity(j-1,r-1);
     if(r>bLen)parities++;
     const w=v-q;v=w<0?-w:w;a[r]=v;
     if(v>1)t=r;
     if(r+1>=L)throw Error("buffer");
    }
    requests+=r;
    if(j>=cut&&t>=cut&&!firstFail){firstFail=[j+1,p,t,a[cut]];}
    if(t>hot)hot=t;
    if(t>maxDepth){maxDepth=t;maxWitness=[j+1,p,t,a[t]];}
    let same=false;
    for(let z=0;z<k&&!same;z++)if(np[z]===p&&nl[z]===t+1){
      let u=0;while(u<=t&&A[z][u]===a[u])u++;same=u>t;
    }
    if(!same){np[k]=p;nl[k]=t+1;k++;if(k>=C)throw Error("state overflow");}
   }
  }
  if(!k)throw Error("empty graph");
  m=k;[A,B]=[B,A];[pos,np]=[np,pos];[len,nl]=[nl,len];peak=Math.max(peak,m);
  if(hot>=0)lastNZ=j+1;
  if((j+1)%1048576===0||j+1===N)counts.push([j+1,hot,maxDepth,peak,m,[...new Set(pos.slice(0,m))]]);
 }
 return {N,cut,maxDepth,maxWitness,peak,firstFail,lastNZ,requests,parities,counts,endpoint:P[N]};
}
const r=directShort(primePowerTape(),238);
if(r.firstFail||r.maxDepth!==237||r.peak!==4||r.requests!==412550961||
 r.parities!==20565446||String(r.maxWitness)!=="10655498,191913703,237,2"||
 String(r.counts.at(-1)[5])!=="310248343")throw Error(JSON.stringify(r));
```
