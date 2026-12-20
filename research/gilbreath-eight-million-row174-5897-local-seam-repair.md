# Either new prime repairs the full row-174 seam, online

[Hadamard's 5897-or-15887 obstruction](https://github.com/eliottcassidy2000/math/blob/b9b31d19d99b9cf8e80703e70d5262caf96e4ca5/research/hadamard-gilbreath-eight-million-row174-seven-wheel-obstruction.md) forbids the unchanged seven-test wheel. The exact converse is now proved **on the seam**: either factor alone, added to the seven baseline tests, forces every row-174 cell with a backward cone inside the 5,000-gap window [5415500,5420500). It uses no exact gaps, endpoint observation, or future bands past the window. This does not certify row 174 elsewhere on the eight-million prefix.

## No marked checkpoint needed

Run the seven-test reachability scan forward from initial prime 3. At layers 5415500 and 5420500 it has a single position, respectively 93,639,701 and 93,731,993. The local fold starts at the former forced position and leaves the right side open. The right singleton is computed, not imposed. Adding either prime preserves both singletons, since it only removes false positions. Within the window split the linked positions at every singleton and share each block-choice variable across both parents of every absolute difference. The verifier applies to all completions simultaneously, not only to sparse edits.

| Tests | Ambiguity blocks | Nonconstant row-174 cells | Largest height there |
|---|---:|---:|---:|
| Original seven | 410 | 4 | 8 |
| Original seven plus 5897 | 409 | 0 | at most 1 |
| Original seven plus 15887 | 409 | 0 | at most 1 |

The original four live cells are 5417978, 5417980, 5417982 and 5417984, with possible maxima 5,6,8,8. Each addition certifies all **4,826** row cells whose required raw half-gaps lie entirely in the window. The result remains true on every longer prefix, since no future bands were needed to obtain it.

## Earlier witnesses do not all persist

Of [the seven disjoint factor witnesses at row 161](https://github.com/eliottcassidy2000/math/blob/762d07692d927e1f94edba36970557ce82f6e67e/research/hadamard-gilbreath-two-million-row161-optimal-replacement-panels.md), only the ones requiring {11,1893757} and {61,341501} still affect row 174. Adding the three named new nearby two-edit witnesses gives this disjoint packing at 174:

| Edited raw indices | Change at first raw index | Complete rejecting primes | One affected row cell |
|---|---:|---|---|
| 1319942,1319943 | +2 | {11,1893757} | 1319801: 0→2 |
| 1319944,1319945 | +2 | {61,341501} | 1319849: 0→2 |
| 5417987,5417988 | −2 | {5897,15887} | 5417978: 1→5 |
| 5417990,5417991 | −2 | {5,19,197233} | 5417974: 1→3 |
| 5417991,5417992 | +2 | {3,71,48871} | 5417980: 0→2 |

Thus any successful whole-row wheel must contain at least five tests (this is not an optimality claim). The 5897 ceiling lower bound remains decisive. In the 5,001-start sparse witness sweep through span 48, there were 86,701 band-preserving balanced edits, of which 188 changed row 174. Only the named 5897-or-15887 witness passed all seven baseline tests. That sweep is an independent diagnostic; the linked symbolic fold above is what certifies the entire window.

## Replays

The first script proves both inferred positions directly from the starting prime and the given bands. Passing the resulting left singleton to the second script gives an independent exact window fold. The third script checks the sparse families without imposing the wheel.
```js
const prefix = ()=>{
const max=93800000,T=5420500,P=new Int32Array(T+1),C=new Uint8Array((max>>1)+1);
let k=0;for(let p=3;p<max&&k<=T;p+=2)if(!C[p>>1]){P[k++]=p;if(p*p<max)for(let j=p*p;j<max;j+=2*p)C[j>>1]=1;}if(k<=T)throw Error("sieve");
let cur=[0], nxt=[],peak=1,q=[3,5,7,11,13,61,151],ans={};
for(let i=0;i<T;i++){let h=(P[i+1]-P[i])/2,l=h<3?h:3+4*((h-3)>>2)+((h-3)&1),d=h<3?0:h===l?1:-1;
 nxt.length=0;
 for(const u of cur){for(let v=u+Math.min(0,d),b=u+Math.max(0,d);v<=b;v++){
  if(v===nxt.at(-1))continue;const w=P[i+1]+4*v;let ok=true;for(const z of q)if(w!==z&&w%z===0){ok=false;break;}if(ok)nxt.push(v);
 }}[cur,nxt]=[nxt,cur];peak=Math.max(peak,cur.length);
 if([5415500,5417800,5418200,5420500].includes(i+1))ans[i+1]=[P[i+1],cur.slice(),peak];
}
return ans;
};
const p=prefix();if(String(p[5415500])!=="93639701,0,5"||String(p[5420500])!=="93731993,0,5")throw Error("singleton");
```

```js
const foldWindow = ()=>{
const max=93800000,P=[],comp=new Uint8Array((max>>1)+1);for(let q=3;q<max;q+=2)if(!comp[q>>1]){P.push(q);if(q*q<max)for(let j=q*q;j<max;j+=2*q)comp[j>>1]=1;}
const a=5415500,b=5420500,n=b-a,D=174;if(P.length<=b)throw Error('sieve');const raw=P.slice(a,b+1).slice(1).map((x,i)=>(x-P[a+i])/2);
const low=raw.map(x=>x<3?x:3+4*((x-3)>>2)+((x-3)&1)), high=low.map(x=>x<3?x:x+2);
function go(Q){
let A=[[0]];for(let i=0;i<n;i++){let w=[];for(const j of A[i])for(const t of new Set([low[i],high[i]])){const h=j+(t-raw[i])/2;if(Q.every(q=>(P[a+i+1]+4*h)%q)&&!w.includes(h))w.push(h);}A.push(w.sort((a,b)=>a-b));}
for(let i=n-1;i>=0;i--)A[i]=A[i].filter(v=>[low[i],high[i]].some(t=>A[i+1].includes(v+(t-raw[i])/2)));
const L=[],x=raw.slice();for(let j=0,i=1;i<=n;i++)if(i===n||A[i].length===1){let paths=[];function walk(k,v,w){if(k===i){paths.push(w);return;}for(const t of new Set([low[k],high[k]])){const h=v+(t-raw[k])/2;if(A[k+1].includes(h))walk(k+1,h,w.concat(t));}}walk(j,A[j][0],[]);L.push({j,i,paths});j=i;}
const dd=[],map=new Map(),memo=new Map();
function mk(v,c){if(c.every(x=>x===c[0]))return c[0];let s=v+":"+c.join();if(!map.has(s)){map.set(s,256+dd.length);dd.push([v,c,Math.max(...c.map(h=>h<256?h:dd[h-256][2]))]);}return map.get(s);}
function op(x,y){if(x===y)return 0;if(x>y)[x,y]=[y,x];if(y<256)return y-x;const key=x*4294967296+y;if(memo.has(key))return memo.get(key);const X=dd[x-256],Y=dd[y-256],v=Math.min(X?.[0]??Infinity,Y[0]);const z=mk(v,L[v].paths.map((_,p)=>op(X?.[0]===v?X[1][p]:x,Y[0]===v?Y[1][p]:y)));memo.set(key,z);return z;}
for(let v=0;v<L.length;v++){let z=L[v];for(let i=z.j;i<z.i;i++)x[i]=mk(v,z.paths.map(w=>w[i-z.j]));}
for(let t=1;t<=D;t++){memo.clear();for(let j=0;j<n-t;j++)x[j]=op(x[j],x[j+1]);}
let hot=[],non=[];for(let j=0;j<n-D;j++){const h=x[j]<256?x[j]:dd[x[j]-256][2];if(h>1)hot.push([a+j,h]);if(x[j]>=256)non.push(a+j);}
return {Q,hot,non,end:A[n],maxBlock:Math.max(...L.map(l=>l.paths.length)),variables:L.filter(l=>l.paths.length>1).length,nodes:dd.length};
}
const Q=[3,5,7,11,13,61,151];return {a,b,res:[go(Q),go(Q.concat(5897)),go(Q.concat(15887))]};
};
const z=foldWindow();if(String(z.res.map(r=>r.hot.length))!=="4,0,0"||z.res.some(r=>String(r.end)!=="0")||String(z.res.map(r=>r.non.length))!=="4,0,0")throw Error(JSON.stringify(z));
```

```js
const sparse = ()=>{
const max=93800000,p=new Int32Array(5426000),comp=new Uint8Array((max>>1)+1);let k=0;for(let q=3;k<p.length&&q<max;q+=2)if(!comp[q>>1]){p[k++]=q;if(q*q<max)for(let j=q*q;j<max;j+=2*q)comp[j>>1]=1;}
const gap=i=>(p[i+1]-p[i])/2,D=174,lo=x=>x<3?x:3+4*((x-3)>>2)+((x-3)&1);
const fac=(x)=>{const a=[];for(let j=0;j<k&&p[j]*p[j]<=x;j++)if(!(x%p[j])){a.push(p[j]);do{x/=p[j];}while(!(x%p[j]));}if(x>1)a.push(x);return a;};
function grid(l,r){let R=[Uint8Array.from({length:r-l+1},(_,i)=>gap(l+i))];for(let t=1;t<=D;t++){let a=R[t-1],b=new Uint8Array(a.length-1);for(let i=0;i<b.length;i++)b[i]=Math.abs(a[i]-a[i+1]);R.push(b);}return R;}
function oracle(R,l,i,j,d){
 let u=i-l,v=j-l,A=new Uint8Array(D+j-i+5),B=A.slice();for(let z=u;z<=v;z++)A[z-u]=R[0][z];A[0]+=d;A[v-u]-=d;
 for(let t=1;t<=D;t++){const a=R[t-1],b=R[t];for(let z=u-1;z<=v;z++)B[z-u+1]=Math.abs((z<u?a[z]:A[z-u])-(z===v?a[z+1]:A[z+1-u]));
  let w=u-1,x=v;while(w<=x&&B[w-u+1]===b[w])w++;if(w>x)return null;while(x>w&&B[x-u+1]===b[x])x--;
  if(w!==u-1)B.copyWithin(0,w-u+1,x-u+2);u=w;v=x;[A,B]=[B,A];
 }
 let vals=[];for(let z=u;z<=v;z++)if(A[z-u]!==R[D][z])vals.push([l+z,R[D][z],A[z-u]]);
 let F=[...new Set(Array.from({length:j-i},(_,k)=>fac(p[i+k+1]+2*d)).flat())].sort((a,b)=>a-b);
 return {i,j,d,F,vals};
}
const naive=[[1094422,1094423,2],[1094423,1094424,-2],[1319942,1319943,2],[1319944,1319945,2],[1319953,1319954,-2],[733594,733595,2],[1094424,1094426,2]];
const old=naive.map(([i,j,d])=>oracle(grid(i-D-1,j+D+1),i-D-1,i,j,d));
const xl=5415500,xr=5420500,L=xl-D-1,rows=grid(L,xr+D+70);let out=[],tested=0;
for(let i=xl;i<=xr;i++)if(gap(i)>=3){let d=gap(i)===lo(gap(i))?2:-2;for(let j=i+1;j<=i+48;j++)if(gap(j)>=3&&(gap(j)===lo(gap(j))?2:-2)===-d){tested++;let w=oracle(rows,L,i,j,d);if(w)out.push(w);}}
return {k,old,out,tested,newHard:out.filter(x=>!x.F.some(y=>[3,5,7,11,13,61,151].includes(y))),maxCeil:Math.max(...out.map(x=>x.F[0]))};
};
const r=sparse();
if(r.tested!==86701||r.out.length!==188||r.maxCeil!==5897||r.newHard.length!==1||
  r.newHard[0].i!==5417987||String(r.old.map(Boolean))!=="false,false,true,true,false,false,false")throw Error("sparse check");
```

Archive parallels: [profile-invisible tournament tape states](https://github.com/eliottcassidy2000/math/blob/0de1615015decdc5f46f7997b9b376a1173bc35e/05-knowledge/results/session168_computational_structures_20261103/turing/NOTE.md) retain a mark rather than infer it from a global output; [the local Collatz scaffolding audit](https://github.com/eliottcassidy2000/math/blob/0de1615015decdc5f46f7997b9b376a1173bc35e/05-knowledge/results/collatz_mod6_20260917_scaffolding_audit.md) distinguishes local exactness from a global theorem; [the 64-cube seam chart](https://github.com/eliottcassidy2000/math/blob/0de1615015decdc5f46f7997b9b376a1173bc35e/05-knowledge/results/fermat_64_seam_tilings_27_frobenius_catalan_20261212.md) gives a separate instance where one fixed layer reduces the state budget without reconstructing every input. These are mechanism parallels, not prime results.
