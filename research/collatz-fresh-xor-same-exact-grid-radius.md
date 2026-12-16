# A fresh XOR reserve does not increase the exact grid-displacement radius

**FINITE-EXACT.** With the T=1373 minus square, the original fourteen products fixed and the grid kN for 1≤k≤1927, let ten additional products be distinct, physically factorable and within radius R of that grid. Require distance five on all twenty tables and require a nondegenerate XOR triangle among the ten fresh reads. The smallest R is **floor(N/4)−206**, the same as the [sharp nine-fresh-read radius](https://github.com/eliottcassidy2000/math/blob/3e1f5ea1bb6053266639ecb16718e3562feb29d1/research/collatz-two-error-exact-grid-displacement-radius.md). The tenth read buys parity structure, but it does not buy smaller displacement. This is a different objective from [minimizing the total count](https://github.com/eliottcassidy2000/math/blob/885c4bd523f685b817c1b01593175cee19510308/research/collatz-two-error-bank-fresh-xor-optimal-twenty-four.md).

## Why the binding word survives the extra read

Every read hits at most two of the first nine named twins. Their combined deficit is eighteen, so a ten-read bank has at most two unused hits, priced at 2 minus the hits of a word. Enumerate all full 20-bit rank-two XOR triples of price at most two; do not identify words with their twin-hit masks. For each triple, subtract its pair-distance contributions and branch on words serving an outstanding pair, within the remaining hit slack. The 27 positive deficits are sufficient because adding reads cannot decrease the other distances. For the lower bound, grant unlimited physical multiplicity up to ten to every available word.

At radius floor(N/4)−206 the relaxed search rules out any repair omitting the word 76234, even though it gives all **155** other candidate triangles every integer product in the windows without checking factors. Thus no smaller radius can work without this word either. In the full windows at this radius that word occurs only in the 15-integer interval from X−14 to X, X=287593994427270674828. The linked nine-read factor certificate proves none of X through X−13 factors inside the original square; the X−14 product enters the window exactly at the stated radius. The ten-product witness below uses that binding product, and its first three full words satisfy 679567 XOR 105583 = 770784 with all four bit patterns present. None of the three is an original read.

```js
const a=[164n,184n,84n,124n,94n,144n,104n,129n,59n,64n],v=6144n*1373n+1n,U=2124n*v-895n,N=v*U;
const mod=(x,p)=>(x%p+p)%p;
const m=a.map(x=>(x*N-mod(x*1229n-4n*1227n,6144n))/4n);m.push(...m.map(x=>x+12n));
const twin=p=>a.reduce((M,_,i)=>M|(Number(((p/m[i])^(p/m[i+10]))&1n)<<i),0);
const B=[3612,4032,5704,6016,6136,6192,7176,7224,7316,7316,7488,7544,7708,7708].map((y,i)=>BigInt(y/4)*N+BigInt([0,0,0,-376,0,-387,0,0,0,-165,0,0,0,25][i]));
const D=[];for(let i=0;i<20;i++)for(let j=0;j<i;j++){const n=5-B.reduce((d,p)=>d+Number((p/m[i]^p/m[j])&1n),0);if(n>0)D.push([i,j,n]);}
const cap=1927n;
const wfn=P=>m.reduce((v,b,i)=>v|(Number(P/b&1n)<<i),0);
const tscore=w=>{let v=0;for(let i=0;i<9;i++)v+=((w>>i)^(w>>(i+10)))&1;return v;};
const delta=w=>D.map(([i,j])=>((w>>i)^(w>>j))&1);
const max=(a,b)=>a>b?a:b,min=(a,b)=>a<b?a:b;
function menu(w){
 let Q=new Map();
 for(let lo=1n;lo<=cap*N+w;){
  const hi=m.reduce((r,d)=>min(r,(lo/d+1n)*d-1n),cap*N+w);
  for(let k=max(1n,(lo-w+N-1n)/N);k<=cap&&k*N-w<=hi;k++){
   const x=max(lo,k*N-w),y=min(hi,k*N+w);if(x>y)continue;const z=wfn(x);
   if(!Q.has(z))Q.set(z,[]);Q.get(z).push([x,y,k]);
  }
  lo=hi+1n;
 }return [...Q].map(([z,cells])=>({z,cells,d:delta(z),s:tscore(z),q:Math.min(10,cells.reduce((r,[x,y])=>r+Math.min(20,Number(y-x+1n)-B.filter(p=>x<=p&&p<=y).length),0))})).filter(o=>o.q>0);
}
function run(Q){
 let by=new Map(Q.map((o,i)=>[o.z,i])), tri=[], able=[];
 const full=(x,y)=>new Set(m.map((_,i)=>((x>>i)&1)*2+((y>>i)&1))).size===4;
 for(let i=0;i<Q.length;i++)for(let j=0;j<i;j++){const k=by.get(Q[i].z^Q[j].z);if(k===undefined||k>=j)continue;if(Q[i].s+Q[j].s+Q[k].s>=4&&full(Q[i].z,Q[j].z))tri.push([i,j,k]);}
 const M=D.map(x=>x[2]), byD=D.map((_,j)=>Q.flatMap((o,i)=>o.d[j]?[i]:[]));let calls=0;
 for(const T of tri){
  const rem=Q.map(o=>o.q);for(const i of T)rem[i]--;
  let init=M.map((x,j)=>Math.max(0,x-T.reduce((s,i)=>s+Q[i].d[j],0)));
  let paid=T.reduce((x,i)=>x+2-Q[i].s,0);
  const tight=D.map(([i,j])=>i===j+10&&j<9);
  const bad=new Set();
  function rec(r,k,c){
   calls++;
   if(r.every(x=>!x))return [];
   if(!k||r.some(x=>x>k)||r.reduce((s,x,i)=>s+(tight[i]?x:0),0)>2*k)return null;
   const code=r.join('')+','+k+','+c+','+rem.map((x,i)=>x<Q[i].q?i+'='+x:'').filter(Boolean).join(';');
   if(bad.has(code))return null;
   let v=null;
   for(let j=0;j<r.length;j++)if(r[j]){
    const A=byD[j].filter(i=>rem[i]&&Q[i].s>=2-c);
    if(!v||A.length<v.length)v=A;
   }
   v.sort((i,j)=>Q[j].d.reduce((x,e,k)=>x+(r[k]?e:0),0)-Q[i].d.reduce((x,e,k)=>x+(r[k]?e:0),0));
   for(const i of v){rem[i]--;
    const t=rec(r.map((x,j)=>Math.max(0,x-Q[i].d[j])),k-1,c-(2-Q[i].s));rem[i]++;
    if(t)return [i,...t];
   }
   bad.add(code);return null;
  }
  const S=rec(init,7,2-paid);if(S)able.push([...T,...S].map(i=>Q[i]));
  if(able.length)return {n:Q.length,tri:tri.length,calls,out:able[0]};
 }
 return {n:Q.length,tri:tri.length,calls,out:null};
}const W=N/4n-220n,r=W+14n,X=287593994427270674828n;
const M=menu(r);
const only=M.find(o=>o.z===76234);
if(!only||String(only.cells.flat())!==[X-14n,X,1903n].join()||M.some(o=>o.s>2))throw Error('seam stock');
const C=run(M.filter(o=>o.z!==76234).map(o=>({...o,q:10})));
if(C.out!==null||C.tri!==155)throw Error('forced word');
const F=[["12798367947","17206916143"],["6263031123","17206916143"],["2285170562","12434757229"],["15828294610","17875977587"],["15990524216","17694619380"],["9517371620","14340648967"],["16845785682","17072162727"],["12563485790","14905935433"],["16516891523","17258834099"],["16104334379","17700966952"]].map(([x,y])=>{x=BigInt(x);y=BigInt(y);const P=x*y,k=(P+N/2n)/N,d=P-k*N;
 if(x<1n||y<1n||x>U||y>U||k<1n||k>1927n||d>r||d< -r)throw Error('physical');
 return P;});
if(new Set([...B,...F]).size!==24||!F.includes(X-14n))throw Error('stock');
for(let i=0;i<20;i++)for(let j=0;j<i;j++)if([...B,...F].reduce((s,p)=>s+Number((p/m[i]^p/m[j])&1n),0)<5)throw Error('distance');
const [x,y,z]=F.slice(0,3).map(wfn);
if((x^y)!==z||new Set(m.map((_,i)=>((x>>i)&1)*2+((y>>i)&1))).size!==4)throw Error('triangle');

```

This is a finite coding and factorability result, not a Collatz descent estimate.
