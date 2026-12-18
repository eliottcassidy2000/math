# Primitive banks are abundant even at decomposable Fano scales

The [full Fano-invariant positive scales](https://github.com/eliottcassidy2000/math/blob/011b66c848bde137eaf752585313537f711812c6/research/littlewood-septenary39-invariant-denominator-eight.md) are 8, 12, 16, 20, …, so 8 and 12 generate the scale semigroup. But that semigroup loses most of the information: at scale 16, **1,769 of 1,842** actual invariant multisets are indecomposable; at scale 20, **15,689 of 17,893** are indecomposable.

Here a multiset is primitive if it is not a sum of two nonempty invariant multisets on the same 5,040-row universe with demands proportional to D. Its scale may decompose. This is not a statement about primitivity after dropping Fano invariance.

| Scale | All banks | Decomposable | Primitive | Primitive with distinct rows | Smallest primitive support |
|---:|---:|---:|---:|---:|---:|
| 8 | 12 | 0 | 12 | 3 | 204 |
| 12 | 228 | 0 | 228 | 18 | 230 |
| 16 | 1,842 | 73 | 1,769 | 5 | 216 |
| 20 | 17,893 | 2,204 | 15,689 | 62 | 262 |

The decomposition count is a **set of actual orbit-count sums**, not a count of pairs of banks. At 16 the only split is 8+8. Its 78 unordered pairs with repetition yield only 73 distinct sums. At 20 the only split is 8+12: 2,736 pairs yield 2,204 distinct sums. Orbit multiplicity vectors retain the physical row identities needed to test equality.

This is the full-group counterpart of [Euler's primitive-bank enumeration on a two-parameter carrier](https://github.com/eliottcassidy2000/math/blob/bf6ab36376b8a6b6a50f7f0a89ea3bbb3b732693/research/septenary392-normalizer-hilbert-basis-27.md). The counts here are complete through 20, not the whole Hilbert basis. They do not decide asymmetric width 39.

## Exact replay

Each cell equation is constant on its marked Fano orbit, so the search uses one representative per orbit. A branch pays one cell in full by enumerating its admissible orbit multiplicities, keeping all residual capacities nonnegative. The output checks uniqueness of the banks and checks that every enumerated sum is indeed among the banks at its scale.

```js
const V=[1,2,3,4,5,6,7], T=[];
const dot=(x,y)=>{let z=x&y;z^=z>>2;z^=z>>1;return z&1;};
const idx=A=>A.reduce((n,x)=>n|1<<(x-1),0);
for(const a of V)for(const b of V)for(const c of V)if(a<b&&b<c)T.push([a,b,c]);
const ID=new Map(T.map((S,i)=>[idx(S),i]));
const desired=new Uint8Array(35*35).fill(1);
for(const [j,S] of T.entries()){
 if(!(S[0]^S[1]^S[2])){
  const u=V.find(x=>S.every(y=>!dot(x,y)));
  for(const [k,R] of T.entries())if(!R.includes(u)&&!(R[0]^R[1]^R[2]))desired[35*j+k]++;
 }else{
  const L=Array.from({length:4},()=>[]);
  for(const v of V)L[S.filter(i=>!dot(i,v)).length].push(v);
  desired[35*j+ID.get(idx(L[2]))]++;
  for(const a of L[1])for(const b of L[1])if(a<b)desired[35*j+ID.get(idx([L[0][0],a,b]))]++;
 }
}

const perms=[];function perm(R,A){if(!A.length){perms.push(R);return;}for(const x of A)perm([...R,x],A.filter(y=>y!==x));}perm([],V);
const cells=P=>T.map((S,j)=>35*j+ID.get(idx(S.map(x=>P[x-1]))));
const bas=perms.filter(P=>V.every(i=>((i&1?P[0]:0)^(i&2?P[1]:0)^(i&4?P[3]:0))===P[i-1]));
const GA=bas.map(P=>[V.map(i=>P.indexOf(i)+1),V.map(x=>V.find(y=>V.every(z=>dot(y,P[z-1])===dot(x,z))))]);
if(GA.length!==168)throw Error("group");
const act=(P,[gi,gt])=>gi.map(i=>gt[P[i-1]-1]);
const C=new Map(),visited=new Set();
for(const P of perms)if(!visited.has(P.join())){
 const O=[...new Map(GA.map(g=>{const Q=act(P,g);return [Q.join(),Q]})).values()];
 O.forEach(Q=>visited.add(Q.join()));const c=new Uint16Array(1225);
 for(const Q of O)for(const i of cells(Q))c[i]++;
 C.set(P.join(""),c);
}
if(C.size!==46||visited.size!==5040)throw Error("orbits");

function liftCounts(C,b){
 const n=C.length,m=b.length;
 const rows=b.map((_,i)=>C.map((c,j)=>[j,c[i]]).filter(x=>x[1]));
 let nodes=0,tries=0;const solutions=[];
 const getcap=(c,b)=>c.reduce((k,v,i)=>v?Math.min(k,Math.floor(b[i]/v)):k,1e9);
 function rec(b, sol){
   nodes++;
   const cap=C.map(c=>getcap(c,b));let i0=-1,k0=Infinity,L0=null;
   for(let i=0;i<m;i++)if(b[i]){
     const arr=rows[i].filter(([j])=>cap[j]);if(arr.reduce((s,[j,w])=>s+cap[j]*w,0)<b[i])return null;
     const g=arr.reduce((p,[j])=>p*(cap[j]+1),1); if(g<k0){k0=g;i0=i;L0=arr;}
   }
   if(i0<0){solutions.push(sol);return null;}
   L0.sort((a,b)=>b[1]-a[1]);
   const tail=Array(L0.length+1).fill(0);for(let k=L0.length-1;k>=0;k--)tail[k]=tail[k+1]+L0[k][1]*cap[L0[k][0]];
   function go(k,b,sol){
    if(!b[i0])return rec(b,sol);
    if(tail[k]<b[i0])return null;
    const [j,w]=L0[k];const max=getcap(C[j],b);
    for(let h=Math.max(0,Math.ceil((b[i0]-tail[k+1])/w));h<=max;h++){
       tries++;const x=go(k+1,h?b.map((u,i)=>u-h*C[j][i]):b,h?[...sol,[j,h]]:sol);if(x)return x;
    }
    return null;
   }
   return go(0,b,sol);
 }
 const witness=rec(b,[]);return {solutions,nodes,tries};
}

const seenCells=new Set(),reps=[];
for(let i=0;i<1225;i++)if(!seenCells.has(i)){
 reps.push(i);
 for(const [gi,gt] of GA){const g=V.map(x=>gi.indexOf(x)+1);
 seenCells.add(35*ID.get(idx(T[Math.floor(i/35)].map(x=>g[x-1])))+ID.get(idx(T[i%35].map(x=>gt[x-1]))));}
}
const keys=[...C.keys()], mat=keys.map(k=>reps.map(i=>C.get(k)[i]));
const size=keys.map(k=>C.get(k).reduce((s,v)=>s+v,0)/35);
const count={}, expected=[[8,12,0,3,204,1],[12,228,0,18,230,4],[16,1842,73,5,216,2],[20,17893,2204,62,262,2]];
for(const [t,...want] of expected){
 const out=liftCounts(mat,reps.map(i=>t*desired[i]));
 const banks=out.solutions.map(S=>{const a=Array(keys.length).fill(0);for(const [i,m] of S)a[i]=m;return a;});
 const D=new Set();
 for(const [s] of expected)if(s<=t-s&&count[s]&&count[t-s])
 for(const a of count[s])for(const b of count[t-s])D.add(a.map((n,i)=>n+b[i]).join(","));
 const K=new Set(banks.map(a=>a.join(",")));
 if(K.size!==banks.length||[...D].some(k=>!K.has(k)))throw Error("bank census");
 const p=banks.filter(a=>!D.has(a.join(",")));
 const h=p.map(a=>a.reduce((s,m,i)=>s+(m?size[i]:0),0)),mn=Math.min(...h);
 const got=[banks.length,D.size,p.filter(a=>a.every(m=>m<=1)).length,mn,h.filter(v=>v===mn).length];
 if(got.join()!==want.join())throw Error("scale "+t);
 count[t]=banks;
}
```
