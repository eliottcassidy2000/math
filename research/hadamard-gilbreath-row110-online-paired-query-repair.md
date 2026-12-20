# Online paired erasures: never query 38,030 of the genuine prime half-gap heights

[Hardy's online rule](https://github.com/eliottcassidy2000/math/blob/66ec1d69bfdbfcb0f8b4dac7440da6c39e5a52a2/research/hardy-gilbreath-row110-online-gap-query-policy.md) left 12,341 genuine nonsingleton heights unread during mask selection. The [offline paired-patch bank](https://github.com/eliottcassidy2000/math/blob/0359196707346921337152f0ac65b0be5ce24f36/research/hadamard-gilbreath-row110-two-site-patch-packing.md) saves more exact inputs during verification but sees all heights while choosing its mask. Combine them by treating the mask as a **proposal that can be repaired**, rather than treating a guessed completion as the actual prime tape.

Supply the band and parity of each of 262,144 half-gaps of consecutive primes from 3 through 3,681,151, and an oracle for exact heights. Half-gaps 1 and 2 are singletons in the coarse alphabet; the others are pairs of same-parity values in four-wide bands starting at 3,7,11,…. Begin at the lower member of each band, reading only 57 nonsingleton heights in the protected left collar. Greedily propose pairs of sites at distance at most three (or singletons); the exact candidate admissibility test replays all options of each patch and requires their union of differing cells to die by row 110 without meeting another accepted patch in any comparison. This proposal step does **not** need the provisional tape to have a binary row 112.

Reveal only the complement of the candidate bank. From the resulting canonical completion, retain just the proposed groups that pass their local replays again. A rejected group is queried at the beginning of the next round so its newly revealed heights can be incorporated without assuming they agree with the provisional tape. This process never reopens a revealed group. When the bank is unchanged, its certificate is sound over all remaining choices; the reference and every patch were checked against exactly the latest disclosed data. Check the leading wall before row 110, the common row 110, and a fully binary row 112.

| Stage | Proposed unread nonsingletons | Cumulative distinct exact queries |
|---:|---:|---:|
| Proposal from lower endpoints | 55,453 | 57 |
| First reveal and prune | 38,340 | 156,912 |
| Second reveal and prune | 38,030 | 174,025 |
| Stable verification | 38,030 | 174,335 |

The other 49,779 entries were already singleton colors. **No deliberately unread gap is ever queried**, including during selection and repair. All 2^38,030 completions preserve the entire seed row, the earlier leading wall, and the binary row at 112. The wrapper constructs the supplied coarse data from a prime sieve for reproducibility; the acquisition routine receives only the coarse array and a read callback, with the query ledger checked against the final bank. The general repair procedure shrinks monotonically, but it does not guarantee a positive savings for every prefix or that the true row 112 is binary on arbitrary prefixes.

```js
function stage(bands,read,N=262144,d=110,w=3,offered=null){
 const keep=new Set(offered?.flat()??[]);
 const A=bands.map((lo,j)=>lo<3?lo:((j<d||(offered&&!keep.has(j)))?read(j):lo));
 const B=[A],U=[new Uint8Array(N)];
 for(let t=0;t<112;t++){
   if(B[t][0]>1)throw Error("wall");
   B.push(B[t].slice(1).map((x,i)=>Math.abs(x-B[t][i])));
   if(t<d)U.push(new Uint8Array(N-t-1));
 }
 const good=B[d].every((x,i)=>x<=((i&1)?1:2))&&B[112].every(x=>x<=1);
 const alt=g=>g+(((g-3)&2)?-2:2),g=[]; let u=new Uint16Array(d+w+4),v=u.slice(),tries=0;
 const taken=new Uint8Array(N);
 function place(G){
   tries++;
   if(G.some(j=>A[j]<3||taken[j]))return false;
   const footprints=[];
   for(let s=1;s<1<<G.length;s++){
     let L=G.at(-1),R=G[0];u.set(A.subarray(L,R+1));
     for(let i=0;i<G.length;i++)if((s>>i)&1)u[G[i]-L]=alt(A[G[i]]);
     for(let t=0;t<=d&&L<=R;t++){
       const r=B[t],m=U[t];let a=Infinity,b=-1;
       for(let i=L;i<=R;i++)if(u[i-L]!==r[i]){
         if(t===d||(i===0&&u[i-L]>1)||m[i]||m[i-1]||m[i+1])return false;
         footprints.push(t*N+i);a=Math.min(a,i);b=i;
       }
       if(b<0)break;
       const l=Math.max(0,a-1),h=Math.min(b,r.length-2);
       for(let i=l;i<=h;i++){
         const x=i>=L&&i<=R?u[i-L]:r[i],y=i+1>=L&&i+1<=R?u[i+1-L]:r[i+1];
         v[i-l]=Math.abs(x-y);
       }
       [u,v]=[v,u];L=l;R=h;
     }
   }
   for(const h of footprints)U[Math.floor(h/N)][h%N]=1;
   for(const j of G)taken[j]=1;
   g.push(G);return true;
 }
 if(offered){for(const G of offered)place(G);}
 else for(let j=N-1;j>=d;j--)if(!taken[j]&&A[j]>=3){
   let found=false;
   for(let k=1;k<=w&&j-k>=d&&!found;k++)if(!taken[j-k]&&A[j-k]>=3)found=place([j,j-k]);
   if(!found)place([j]);
 }
 return {good,tries,groups:g,marks:g.reduce((a,G)=>a+G.length,0),pairs:g.filter(G=>G.length===2).length};
}
const N=262144,S=new Uint8Array(Math.ceil(2*N*Math.log(2*N))),P=[];
for(let i=2;i<S.length&&P.length<N+2;i++)if(!S[i]){P.push(i);for(let j=i*i;j<S.length;j+=i)S[j]=1;}
const raw=Uint16Array.from({length:N},(_,i)=>(P[i+2]-P[i+1])/2);
const bands=raw.map(g=>g<3?g:g-((g-3)&2));
const reads=new Set(),read=j=>{reads.add(j);return raw[j];};
let r=stage(bands,read);
if(r.marks!==55453||reads.size!==57)throw Error("proposal");
while(true){const old=r.marks;r=stage(bands,read,N,110,3,r.groups);if(r.marks===old)break;}
if(r.marks!==38030||reads.size!==174335||!r.good||r.groups.flat().some(j=>reads.has(j)))throw Error("oracle replay");
```
