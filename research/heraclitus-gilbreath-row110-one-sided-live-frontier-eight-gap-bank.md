# Eight-gap blocks: a one-sided live frontier leaves 80,872 raw heights unread

This is a simpler exact-row refinement of [Euclid's adaptive eight-gap certificate](https://github.com/eliottcassidy2000/math/blob/8dfdefddf0469dee59c2f18abdbb9113223ab3b1/research/euclid-gilbreath-row110-adaptive-eight-gap-erasure.md). Keep the same 255 local nonreference assignments, the same standard four-wide bands and parity (including {1,3} and {2,4}), and the same rooted prime half-gap prefix. Replace the block's **extinction time** as a spacer by a single rightmost-live frontier scalar. This gives 10,109 blocks, or **80,872 independently ambiguous heights**, versus 6,865 blocks and 54,920 with the extinction-time jump. It is not a comparison against bigger banks using different group widths, interval boxes, or a weaker seed condition.

For a block starting at k, let R_t be the rightmost changed cell at depth t, maximized over its assignments, omitting depths where nothing changes. At t=0, R_0=k+7. A later block starting at q cannot influence any cell left of q−t at depth t. Thus the sharp threshold **for this one-sided cone-separation test** is

```
q >= 2 + max_t (R_t+t).
```

The distance of at least two prevents any update from seeing changed parents from both blocks. Requiring it at each step for the next block also proves it for all subsequent blocks. Induct on layers: every changed child uses at most one block, so its value agrees with that block's isolated replay. Output cones may overlap when no live values interact. All certified blocks die by depth 110, so the entire seed and earlier wall are common. Its exact row 112 is binary; a verifier that deliberately throws away the exact even-lane seed heights can instead apply the [weaker cap-and-parity transport through 128](https://github.com/eliottcassidy2000/math/blob/8b2d7a1bd8cea9e1744d3b7b4ed0655457a0d5b7/research/heraclitus-gilbreath-backward-wall-quotas-optimal-sparse-reads.md).

First triples (start, extinction depth, next lower bound): (10,11,23), (23,13,37), (37,17,51), (51,19,69). The [fixed list of starts](https://github.com/eliottcassidy2000/math/blob/47c4bba2821e2841a222f8c9d2d298166caa422c/research/data/heraclitus-gilbreath-row110-one-sided-frontier-starts.txt) takes two characters per increment, low six bits first, with alphabet `ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/`, ignoring whitespace, and accumulated from position zero. The fixed list is auxiliary data chosen offline, not a policy that decides which reads to acquire without ever seeing the originals.

## Replay

The first call with an exact reference compiles starts. The verification call uses only the supplied start list and the coarsened observations: start from the **lower** value in every marked band, and check all nonreference branches on each block again. It does not query any omitted value. Original prime generation in this fixture is separate from verification.

```js
function bank(input, starts=null){
const N=262144,D=110,K=8;
const R=[input];
if(Math.max(...R[0].slice(0,65536))>253||R[0].some(x=>x>253))throw Error("range");
for(let d=1;d<=D;d++){
 const z=R.at(-1);
 R.push(Uint8Array.from({length:z.length-1},(_,i)=>Math.abs(z[i+1]-z[i])));
}
if(R.some(a=>a[0]>1)||R[D].some((a,i)=>a>((i&1)?1:2)))throw Error("reference seed");
function lifetime(k){
 let Q=[],next=k+K+1;
 for(let m=1;m<(1<<K);m++)Q.push(Uint8Array.from({length:K},(_,j)=>{
  const x=R[0][k+j], r=x%4;
  return (m>>j&1)?x+(r===0||r===3?-2:2):x;
 }));
 for(let d=1;d<=D;d++){
  const l=Math.max(0,k-d),r=Math.min(k+K-1,N-d-1);
  const oldl=Math.max(0,k-d+1),oldr=Math.min(k+K-1,N-d);
  const V=[],H=new Set();
  for(const a of Q){
   const v=new Uint8Array(r-l+1);let diff=false;
   for(let j=l;j<=r;j++){
    const u=j<oldl?R[d-1][j]:a[j-oldl];
    const b=j+1>oldr?R[d-1][j+1]:a[j+1-oldl];
    const c=Math.abs(b-u);
    if(j===0&&c>1)return 0;
    v[j-l]=c;if(c!==R[d][j]){diff=true;next=Math.max(next,j+d+2);}
   }
   if(diff){const key=String.fromCharCode(...v);if(!H.has(key)){H.add(key);V.push(v);}}
  }
  if(!V.length)return [d,next];Q=V;
 }
 return 0;
}

if(starts){
 let max=0;
 for(let j=0;j<starts.length;j++){
   const s=starts[j], z=lifetime(s);
   if(!z||j+1<starts.length&&z[1]>starts[j+1])throw Error([j,s,z]);
   max=Math.max(max,z[0]);
 }
 const one=R[D].slice(1).map((x,i)=>Math.abs(x-R[D][i]));
 const two=one.slice(1).map((x,i)=>Math.abs(x-one[i]));
 if(one.every(x=>x<=1)||!two.every(x=>x<=1))throw Error("binary row");
 return {groups:starts.length, marks:starts.length*K, max};
}
let out=[],fail=[],max=0;
for(let k=10;k<=N-K;){
 const test=lifetime(k);
 if(test){const [d,next]=test;out.push([k,d,next]);max=Math.max(max,d);k=next;}
 else {fail.push(k);k++;}
}
return {groups:out.length,marks:out.length*K,max,fail,first:out.slice(0,6),out};
}
function decodeStarts(txt){
 const alphabet="ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/",s=txt.replace(/\s/g,""),out=[];
 let k=0;
 if(s.length!==20218||[...s].some(x=>!alphabet.includes(x)))throw Error("bank length");
 for(let i=0;i<s.length;i+=2){k+=alphabet.indexOf(s[i])+64*alphabet.indexOf(s[i+1]);out.push(k);}
 if(out[0]<0||out.at(-1)+8>262144||out.some((k,i)=>i>0&&k-out[i-1]<8))throw Error("positions");
 return out;
}
function fixture(starts){
 const N=262144,L=3900000,S=new Uint8Array(L),P=[],marked=new Uint8Array(N);
 for(let i=2;i<L&&P.length<N+2;i++)if(!S[i]){P.push(i);for(let j=i*i;j<L;j+=i)S[j]=1;}
 if(P.at(-1)!==3681151)throw Error("prime");
 if(starts)for(const j of starts)for(let i=0;i<8;i++)marked[j+i]=1;
 return Uint8Array.from({length:N},(_,i)=>{const g=(P[i+2]-P[i+1])/2;return g-(marked[i]&&((g-1)&2)?2:0);});
}
// const starts=decodeStarts(maskText);
// bank(fixture(starts),starts) returns {groups:10109,marks:80872,max:110}.
// bank(fixture(null)) recovers the original greedy compiler choices.
```

This does not establish renewal of suitable seeds on all prime prefixes.
