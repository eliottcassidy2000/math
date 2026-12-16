# The 64 Gilbreath motifs without a trusted mark count

The [trusted-count study](https://github.com/eliottcassidy2000/math/blob/f23f411edcdc2566bde25afbe0523eaf2a05ddec/research/fermat-gilbreath-sixty-four-motif-prime-read-budget.md) fixes the mark count as free and reliable. Remove that side information. Every report gives just the number of occupied residues at one distinct prime p>5, and any one report may be wrong.

| Required distance | Fewest fixed reads | Least largest prime at that budget | Witness |
|---|---:|---:|---|
| 1 | 4 | 29 | 17,19,23,29 |
| 2 | 5 | 53 | 19,31,37,41,53 |
| 3 | 8 | 47 | 11,17,23,29,31,37,41,47 |
| 4 | 9 | 89 | 11,23,31,37,41,47,59,71,89 |
| 5 | 12 | 71 | 11,13,17,19,23,29,31,37,41,47,59,71 |

**Feedback still needs exactly five reads for one wrong report**, just as with the trusted count. No larger prime than **47** is needed, and 47 is necessary at that budget. Without errors the corresponding feedback threshold is three reads with cap 23. In particular the extra uncertainty increases the universal fixed one-error budget from six to eight, but leaves the worst-case feedback cost unchanged.

### Exact finite replay

The codebook generation and fixed distance multicover are adapted from the cited trusted-count study. Its 143 equal-count pairs become all 2,016 pairs. Above 206 a prime reports the cardinality exactly when not corrupted; all such primes implement the same query function, but **different primes remain separate available reads**. The replay includes 13 distinct copies of this function, more than all the depths tested, so a lower bound does not accidentally disallow repeated measurements of the count at different large primes.

For feedback, a state has two disjoint survivor masks (zero or one past disagreement) and a mask of used primes. Each possible answer updates those masks, including an out-of-alphabet wrong value. A branch which can leave the entire state unchanged cannot improve a policy: skip that query and use the unchanged-state continuation directly. With two zero-disagreement candidates, two remaining reads cannot resolve one error; with one zero- and one one-disagreement survivor, one read cannot resolve them. The replay proves both infeasibility below the reported bounds and explicit policies at the bounds. The columns are numerical residue counts of a finite codebook, not geometric tournament tilings or observed consecutive-prime runs.

```js
const E=[[0,3,8,18,29,32,53],[0,6,14,27,41,47,71]],D=[[60,63],[72,75]],ph=[0,3],P=[];
for(let q=2;q<=277;q++)if(P.every(p=>q%p))P.push(q);
const mod=(a,p)=>(a%p+p)%p;
const clash=([a,h],[b,k])=>k-h<D[a][b];
const shape=X=>[...new Set(X.flatMap(([a,h])=>E[a].map(i=>i+h)))].sort((a,b)=>a-b);
const adm=S=>P.filter(p=>p>5&&p<=S.length).every(q=>new Set(S.map(x=>x%q)).size<q);
function extend(R){
 let T=[];for(const [X,S] of R){
   const hmax=Math.max(...X.map(([a,h])=>h+Math.max(...D[a])));
   for(let a=0;a<2;a++)for(let h=X.at(-1)[1]+1;h<hmax;h++)
    if(!mod(h-ph[a]+ph[X[0][0]],15)&&X.some(z=>clash(z,[a,h]))){
     const Y=[...X,[a,h]],U=shape(Y);if(adm(U))T.push([Y,U]);
    }
 }return T;
}
let R=[[[[0,0]],E[0]],[[[1,0]],E[1]]],C=[R];while(R.length&&C.length<12){R=extend(R);C.push(R);}

const X=C.slice(0,5).flat(),w=Math.max(...X.map(([,S])=>S.at(-1)));
const J=P.filter(p=>p>5&&p<=277),A=X.map(([,S])=>[S.length,...J.map(p=>new Set(S.map(h=>h%p)).size)]);
const V=[];for(let i=0;i<A.length;i++)for(let j=0;j<i;j++)V.push([i,j]);
const B=J.map((p,k)=>[p,V.reduce((s,[i,j],h)=>s|(A[i][k+1]!==A[j][k+1]?1n<<BigInt(h):0n),0n)]).filter(q=>q[1]);
let Q=B;
const pc=x=>{let n=0;for(;x;x&=x-1n)n++;return n;},F=(1n<<BigInt(V.length))-1n;
const bits=V.map((_,j)=>Q.reduce((m,[p,z],i)=>m|(z>>BigInt(j)&1n?1n<<BigInt(i):0n),0n));
function solve(d,num){
 let memo=new Set();
 function f(B,used,L){
  if(B[d-1]===F)return L;if(L.length===num||memo.has(used))return null;memo.add(used);
  let branch=null,nb=1e9;
  let outstanding=B.map(x=>F&~x),rest=num-L.length;
  for(let i=0;i<V.length;i++){
   let k=BigInt(i),rem=outstanding.reduce((sum,m)=>sum+Number(m>>k&1n),0);if(!rem)continue;
   let e=bits[i]&~used,n=pc(e);if(n<rem||rest<rem)return null;
   let b=n/rem;if(b<nb){nb=b;branch=e;}
  }
  const need=outstanding.reduce((s,b)=>s+pc(b),0);
  let gains=Q.map(([,b],i)=>[i,pc(b&outstanding[d-1])]).filter(([i])=>!(used>>BigInt(i)&1n));gains.sort((x,y)=>y[1]-x[1]);
  if(gains.slice(0,rest).reduce((s,x)=>s+x[1],0)<need)return null;
  for(const [i] of gains)if(branch>>BigInt(i)&1n){let b=Q[i][1];let v=f(B.map((m,j)=>m|(j?B[j-1]&b:b)),used|1n<<BigInt(i),[...L,Q[i][0]]);if(v)return v;}
  return null;
 }
 let z=f(Array(d).fill(0n),0n,[]);return [z,memo.size];
}

const sizes=[4,5,8,9,12],caps=[29,53,47,89,71];
if(X.length!==64||V.length!==2016||w!==206)throw Error("codebook");
for(let d=1;d<=5;d++){
 const n=sizes[d-1],p=caps[d-1];
 Q=B;if(solve(d,n-1)[0])throw Error("size");
 Q=B.filter(x=>x[0]<p);if(solve(d,n)[0])throw Error("cap");
 Q=B.filter(x=>x[0]<=p);const a=solve(d,n)[0];
 if(!a||new Set(a).size!==n||V.some(([i,j])=>a.filter(p=>A[i][J.indexOf(p)+1]!==A[j][J.indexOf(p)+1]).length<d))throw Error("witness");
}
const feedback=(cap,e,dep)=>{
const G=J.map((p,k)=>[p,k]).filter(([p])=>p<=cap),H=G.map(([p,k])=>{const C=new Map();A.forEach((r,i)=>C.set(r[k+1],(C.get(r[k+1])??0n)|(1n<<BigInt(i))));return [...C.values()]});
const F=(1n<<BigInt(A.length))-1n, L=Array.from({length:H.length},(_,i)=>1n<<BigInt(i)),M=new Map();let xcount=0;const pc=n=>{let c=0;while(n){n&=n-1n;c++}return c};
function go(u,v,m,d){
 const w=u|v;if(!(w&(w-1n)))return [];
 if(!d||e&&d<=2&&(u&(u-1n))||e&&d===1&&u&&v)return null;
 let a=[u,v,m,d].join();if(M.has(a))return null;
 const opts=[];for(let i=0;i<H.length;i++)if(!(m&L[i])){
 const B=e?H[i].concat([0n]):H[i];let next=[];
 for(let b of B){let U=u&b,V=e?(v&b)|(u&~b):0n;if(U===u&&V===v){next=[];break}next.push([U,V,e?pc(U)*3+pc(V):pc(U)]);}
 if(next.length){next.sort((a,b)=>b[2]-a[2]);opts.push([i,next,next[0][2]])}
 }
 opts.sort((a,b)=>a[2]-b[2]);
 for(let [i,next] of opts){let z=[],ok=true;for(let [U,V] of next){let r=go(U,V,m|L[i],d-1);if(!r){ok=false;break}z.push(r)}if(ok)return [G[i][0],z]}
 M.set(a,1);return null;
}
const r=go(F,0n,0n,dep);return {r,states:M.size};
};
for(const [e,d,p] of [[0,3,23],[1,5,47]]){
 const pm=J[J.indexOf(p)-1];
 if(feedback(277,e,d-1).r||feedback(pm,e,d).r||!feedback(p,e,d).r)throw Error("adaptive cutoff");
}
```
