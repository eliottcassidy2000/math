# The global writable-window minimum is eighteen slots

Complement [Euler's sharp fourteen-mark interleaving](https://github.com/eliottcassidy2000/math/blob/d1ac1949110d90ad63ba72e391fce0118b118d5c/research/prouhet-sharp-disjoint-interleaved-fourteen-mark-window.md) and the [overlaid alternative-switch frontier](https://github.com/eliottcassidy2000/math/blob/3d237ff746fb046f009d04e416ce6efd038bfdb0/research/prouhet-sharp-overlaid-second-moment-window.md). If all switches must have **disjoint writable supports**, the absolute minimum common width is **18**. The minimum number of marks at that width is **16**. The complete tradeoff is:

| Layout requirement | With 14 marks | Smallest width overall (16 marks there) |
|---|---:|---:|
|Separate trimmed windows|21|18|
|Disjoint writable supports, interleaving allowed|19|18|
|Overlapping alternatives (only one used at a time)|12|10|

Here every binary switch preserves counts and colored positional moments through degree two, and the gcd of all raw jumps must be exactly (b−1)^3 in every integer radix. Disjoint writable support means one may apply either edit or both without conflicting assignments. Nothing here requires mixed-radix histograms to remain fixed.

## Global lower bound and construction

Each nonzero switch has at least 6 marks and an even number of marks. A universal library needs at least 14 marks by the sharp-mark theorem. Within width ≤17 and disjoint supports there can therefore be only two switches, with total marks 14 or 16. Their partitions are 6+8, 6+10, or 8+8. The census below rules out every such layout already at b=2: no pair has coprime radix-two jumps after the common factor, which at b=2 is one. This also independently checks the impossibility of 14 marks through width 18.

At width 18 simply place the width-eight (1,2,4) template in slots 0,…,7 and the width-ten (1,3,5) template in slots 8,…,17. These have disjoint writable supports, sixteen marks total, and their quotient geometric sums have pairwise coprime indices across templates, as in the overlaid construction. Translation multiplies the second jump by b^8, which cannot add a common prime factor because the first trimmed jump has constant coefficient ±1.

## Exactly twelve optimal translated layouts

Trim the joint layout so its first mark is at zero. Mod out by independent sign reversal of the two templates and by exchanging the two templates; do not mod out by reflection unless specified. At width eighteen and sixteen marks there are **twelve** universally valid layouts. Eight use 8+8 marks and four use 6+10. Six layouts are individually reflection-symmetric; the other six pair up, so there are nine reflection types.

The same enumeration yields exactly twelve layouts even when testing only radix two. For each, the integer polynomial quotients by (z−1)^3, after trimming each component separately, have resultant +1 in the sign convention of the code. Consequently they are coprime modulo every prime and their evaluations at every radix are coprime. Account for the monomial of the later template as above. Thus the b=2 short list is also the universal list; no bounded search over radices is substituted for proof.

## Exact replay

```js
function census(n,w){
 const M=new Map(), out=[];
 for(let s=1;s<(1<<n);s++){
  const A=[];for(let i=0;i<n;i++)if(s>>i&1)A.push(i);
  if(A.length!==w)continue;
  const k=[A.reduce((s,x)=>s+x,0),A.reduce((s,x)=>s+x*x,0)].join();
  const t=M.get(k)??[];
  for(const [u,B] of t)if(!(s&u)&&((s|u)&1)&&((s|u)>>(n-1)&1))out.push([A,B]);
  t.push([s,A]);M.set(k,t);
 }
 return out;
}

function pol([A,B]){const a=Array(1+Math.max(...A,...B)).fill(0n);for(const i of A)a[i]=1n;for(const i of B)a[i]=-1n;for(let k=0;k<3;k++){const q=Array(a.length-1).fill(0n);q[q.length-1]=a.at(-1);for(let i=q.length-2;i>=0;i--)q[i]=a[i+1]+q[i+1];if(a[0]+q[0])throw Error("div");a.splice(0,a.length,...q);}return a;}
function res(A,B){const a=A.toReversed(),b=B.toReversed(),n=a.length+b.length-2;const M=Array.from({length:n},()=>Array(n).fill(0n));for(let i=0;i<b.length-1;i++)for(let j=0;j<a.length;j++)M[i][i+j]=a[j];for(let i=0;i<a.length-1;i++)for(let j=0;j<b.length;j++)M[i+b.length-1][i+j]=b[j];let s=1n,d=1n;for(let k=0;k<n-1;k++){if(!M[k][k]){let q=k+1;while(q<n&&!M[q][k])q++;if(q===n)return 0n;[M[k],M[q]]=[M[q],M[k]];s=-s;}for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++)M[i][j]=(M[i][j]*M[k][k]-M[i][k]*M[k][j])/d;for(let i=k+1;i<n;i++)M[i][k]=0n;d=M[k][k];}return s*M.at(-1).at(-1);}
const J=([A,B])=>Math.abs(A.reduce((s,i)=>s+2**i,0)-B.reduce((s,i)=>s+2**i,0));
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
const A=[];
for(let w=3;w<=5;w++)for(let n=7;n<=18;n++)for(const z of census(n,w))
 A.push([w,n,z,z.flat().reduce((s,i)=>s|(1<<i),0),J(z)]);
const pack=x=>x.map(p=>p.map(v=>v.slice().sort((a,b)=>a-b).join(",")).sort().join("/")).sort().join("|");
let valid=[];
for(let L=14;L<=18;L++){
 const count=[0,0], hit=[0,0];
 for(const a of A)for(const b of A){
  const w=a[0]+b[0];if(![7,8].includes(w)||2*w>L||a[1]>L)continue;
  for(let d=1;d+b[1]<=L;d++){
   if(a[3]&(b[3]<<d))continue;
   count[w-7]++;if(gcd(a[4],b[4])!==1)continue;hit[w-7]++;
   if(L===18&&w===8){
    if(res(pol(a[2]),pol(b[2]))!==1n)throw Error("resultant");
    valid.push([w,a[0],b[0],a[2],b[2].map(S=>S.map(i=>i+d))]);
   }
  }
 }
 const expected={14:[0,0,0,0],15:[8,0,0,0],16:[34,21,0,0],17:[110,96,0,0],18:[340,355,0,12]};
 if([...count,...hit].join()!==expected[L].join())throw Error("layout census");
}
const actual=new Set(valid.map(z=>pack(z.slice(3))));
let fixed=0,even=0;
for(const z of valid){const a=pack(z.slice(3)),b=pack(z.slice(3).map(t=>t.map(S=>S.map(i=>17-i))));
 if(!actual.has(b))throw Error("reflection closure");if(a===b)fixed++;if(z[1]===4)even++;}
if(actual.size!==12||fixed!==6||even!==8)throw Error("type census");
```
These conclusions optimize integer writable geometry, not a prime-weighted distribution.
