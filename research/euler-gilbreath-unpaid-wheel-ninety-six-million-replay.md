# Unpaid wheel shapes through 96 million: one actual match

Starting with the two arithmetically admissible double-zero shapes from [the all-translate branch analysis](gilbreath-double-zero-wheel-two-arithmetic-futures.md), the code generates up to five further unpaid steps, deduplicates by translation, and scans exact consecutive-prime windows. It finds just the original long witness starting at 18,540,463, with final prime 18,540,521. No short-base witness and no further unpaid descendant matched. The census is for these oriented shapes, not their reflections or all Gilbreath patterns.

The 500-span cutoff is harmless only if applied to the *catalog*, too. Accordingly the precise statement is that the two base shapes and all generated descendants of span at most 500 were checked through 96 million. The admissibility test includes all primes required for at most fourteen labels. The original nine-prime witness was recovered, checking indexing. No extrapolation beyond the tested bound is implied.

```js
const limit=96000000,S=new Uint8Array((limit>>1)+1);S[0]=1;
for(let p=3;p*p<=limit;p+=2)if(!S[p>>1])for(let j=p*p;j<=limit;j+=2*p)S[j>>1]=1;
const A=[0,2,12,14,18,20,24], seeds=[[-16,...A,30],[-16,...A,42]];
function rows(a){let x=a.slice(1).map((z,i)=>(z-a[i])/2),r=[];while(x.length){r.push(x);x=x.slice(1).map((z,i)=>Math.abs(z-x[i]));}return r;}
function ext(a){const r=rows(a);let out=[];for(const s of [0,-1])for(let y=1;y<=r.slice(0,-1).reduce((t,b)=>t+b.at(s),0);y++){let b=s===0?[a[0]-2*y,...a]:[...a,a.at(-1)+2*y];if(rows(s===0?b.slice(0,-1):b.slice(1)).at(-1)[0]===0&&[3,5,7,11,13,17].every(p=>new Set(b.map(x=>(x%p+p)%p)).size<p))out.push(b);}return out;}
const prep=seeds.map(x=>{let F=[x],out=[F];for(let i=0;i<5;i++){F=[...new Map(F.flatMap(ext).map(b=>[b.join(),b])).values()];out.push(F);}return out;});
const patterns=new Map;
prep.forEach((v,j)=>v.forEach((f,k)=>f.forEach(a=>patterns.set(a.map(x=>x-a[0]).join(),[j,k]))));
let q=[],counts=Array.from({length:2},()=>Array(6).fill(0)),first=counts.map(a=>a.map(()=>null));
for(let p=3;p<=limit;p+=2)if(!S[p>>1]){q.push(p);if(q.length>14)q.shift();if(q.length<9)continue;for(let k=0;k<=5&&k<=q.length-9;k++){const v=q.slice(-9-k);if(v.at(-1)-v[0]>500)continue;const z=patterns.get(v.map(p=>p-v[0]).join());if(z){counts[z[0]][z[1]]++;if(first[z[0]][z[1]]===null)first[z[0]][z[1]]=v;}}}
console.log({limit,counts,first,patterns:patterns.size});
```
