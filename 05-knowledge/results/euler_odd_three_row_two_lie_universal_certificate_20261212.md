# Exact adaptive two-lie budget for every odd three-row rook board

For all odd \(n\ge3\), recovering a \(3\times n\) binary cross-cut up to global complement, with at most two wrong answers to same-row or same-column comparisons, takes exactly
\[
(9n+5)/2
\]
adaptive reads in the worst case. This is a finite certificate completing the [Hadamard locality reduction](https://github.com/eliottcassidy2000/math/commit/ee0fba2a5316dd51fb2f3a9829b382cb9ea65712) for Euclid's template, combined with an unrestricted lower bound.

## Lower bound for odd N

Let N be odd, let e>=2 be even, and put \(L=\lceil(e+1)N/2\rceil\). A pair-XOR strategy needs at least \(L+e\) queries. Follow a completely truthful branch of a purported strategy with budget \(L+e-1\). Its final multigraph has minimum degree \(e+1\), since otherwise a singleton flip could imitate the transcript. At any prefix ending with query \(j>L\), if either endpoint's prefix degree is at most \(e+1\), reverse reply j. A matrix flipping that endpoint can match the altered prefix with at most e lies (one fewer than the prefix degree). It can then answer truthfully, and the original matrix can mimic it since it has e-1 lies left and fewer than e future queries remain. Thus both endpoints have degree at least \(e+2\), so rolling back query j preserves the minimum degree. At the prefix of length L there is just one over-degree vertex. The last query has a low-degree endpoint. Reverse its reply and repeat the same argument, now with at most e-1 future queries. Contradiction. At \(e=2,N=3n\) this is the stated lower bound.

## First bank and all rival cuts

Use the three-row template in Hadamard's compact coordinate \(j=-2i\bmod n\). The top row is a cycle of step -2, the middle a path made by deleting (0,-4) from its step -4 cycle. At each column join both upper rows to the bottom, except that the top-bottom edge in column -2 is omitted. Bottom components are adjacent pairs and one final three-vertex path. There are \((9n-3)/2\) reads in this first bank. The remaining task is to certify four follow-ups.

Normalize the true input to zero by XOR translation. A cut is a distinct candidate input modulo complement; normalize its shore by the smaller top-row side, which is unique because n is odd. If the first pass has zero, one or two lies at a set F, every rival cut K has size at most four. In fact it needs \(|K\triangle F|\le2\). The first bank has minimum cut size at least two (Hadamard's argument using the completion before omitting two disjoint edges); the code also asserts this for every enumerated board.

For \(n\ge7\), the structural reduction gives that the top is empty or a cycle interval of at most six vertices. The following cuts enumeration does not require testing arbitrary cut subsets:
- Put \(U\) for the selected positions on the middle path and \(T\) for those of the top. If \(T\ne\varnothing\) it costs two horizontal crossings. Zero middle crossings forces \(U=\varnothing\): a full middle would need at least \(n-|T|-1>2\) vertical crossings. One middle crossing means an end segment, with \(|U|\le|T|+2\). At two middle crossings no vertical read can cross; then \(U=T\) or it differs from T only at -2.
- If \(T=\varnothing\), \(b\) middle crossings give \(|U|\le5-b\) from the vertical costs, including the one omitted edge. At zero crossing U is empty. One crossing gives an end segment; two give an interior interval or two end segments. Three crossings require exactly two vertices, one a path endpoint and one interior. Four would require at most one vertex, impossible.
- With the upper rows fixed, enumerate the subsets of each bottom component meeting \(T\cup U\cup\{-2\}\) with the remaining budget. A nonempty subset in any other bottom component costs at least three (two vertical edges per selected vertex, plus at least one horizontal edge for a partial singleton). Therefore at most one untouched component can contribute. Each component has size two or three, so this enumeration is exhaustive with a constant-size choice at each. For n=3,5 simply enumerate all normalized shores literally.

Cuts of size two contribute to F of size two only when F intersects them; cuts of size three or four contribute only when F is an internal pair of their crossing edges. Index only the transcripts F with at least one rival; all others are automatically resolved. For a surviving candidate its remaining budget is \(2-|K\triangle F|\).

## Exact four-query verifier

A continuation query is determined on a finite rival list by its mask of candidates on which it reads 1. The legal masks are exactly XORs of two cell-value patterns in one row or column. Compute the row pattern sets (including zero when unused columns remain) and the three patterns in each used column. An everywhere constant query cannot improve a worst-case depth since its truthful branch spends no candidate's budget. For each reply keep every candidate capable of producing it and decrement its remaining lie allowance if necessary. A depth-h solution exists if the list is a singleton, or some legal mask has both children solvable at depth h-1. The pruning sphere bound is valid: after padding, each candidate contributes \(\sum_{i=0}^b\binom h i\) possible transcripts when it has b lies available, and the sets must be disjoint.

The test runs on every odd width from 3 through 623. Hadamard's isomorphism of continuation problems reduces every larger odd width to 623, preserving all query masks and remaining lie budgets. Thus the first-bank cost plus four is a universal upper bound, not a numerical interpolation. The computation is entirely finite and checks local decoding, not any open number-theory conjecture.

## Reproducible certificate

The full run checked **5,666,114** nontrivial continuation states generated by **735,834** small cuts. No list had more than 7 candidate matrices. At width 623 the minimum repair-depth histogram for depths 1,2,3,4 was 27,868; 60; 8,410; 16. All unspecified transcripts have no rival.

```js
function odd(n, brute=false, repair=true){
const E=[],O=[],add=(a,b)=>E.push([a,b]);const mod=x=>(x%n+n)%n;
for(let j=0;j<n;j++){add(j,mod(j-2));add(n+j,n+mod(j-4));add(j,2*n+j);add(n+j,2*n+j);}
for(let j=0;j<n-1;j+=2)add(2*n+j,2*n+j+1);add(3*n-2,3*n-1);
for(let i=E.length-1;i>=0;i--){let [a,b]=E[i];if(a===n-2&&b===3*n-2||a===n&&b===2*n-4)O.push(E.splice(i,1)[0]);}
const M=E.length,N=3*n,I=Array.from({length:N},()=>[]);E.forEach(([a,b],e)=>{I[a].push([b,e]);I[b].push([a,e]);});
let cuts=[],seen=new Set();
function submit(L,K){
const sorted=L.slice().sort((a,b)=>a-b),key=sorted.join(',');
if(seen.has(key)||!L.length)return;seen.add(key);
if(!K){const B=new Set(L);K=[];for(const a of L)for(const [b,e] of I[a])if(!B.has(b)){K.push(e);if(K.length>4)return;}}
cuts.push([sorted,K.sort((a,b)=>a-b)]);}
if(brute){ const L=[];for(let v=1;v<2**(3*n);v++){if(pc(v&((1<<n)-1))>(n-1)/2)continue; L.length=0;for(let x=v;x;x&=x-1)L.push(31-Math.clz32(x&-x));submit(L);}
}else{
let comps=[];for(let c=0;c<n-3;c+=2)comps.push([c,c+1]);comps.push([n-3,n-2,n-1]);
const owner=new Map();comps.forEach(c=>c.forEach(x=>owner.set(x,c)));
let A=Array.from({length:n},(_,i)=>mod(-4*(i+1))); // path: -4,...,0, missing 0--(-4)
const pre=k=>A.slice(0,k),suf=k=>A.slice(n-k);let zeros=[];
for(const c of comps)for(let u=1;u<(1<<c.length);u++){
 let B=c.filter((_,i)=>(u>>i)&1),cost=2*B.length+c.slice(1).filter((_,i)=>((u>>i)^(u>>(i+1)))&1).length;
 if(cost<=4)zeros.push([c,B,cost]);
}
const seenTU=new Set();
function space(T,U,h){
const tag=T.slice().sort((a,b)=>a-b).join(',')+';'+U.slice().sort((a,b)=>a-b).join(',');
if(seenTU.has(tag))return;seenTU.add(tag);if(h>4)return;
const TS=new Set(T),US=new Set(U),axes=[],hot=new Set([...T,...U,n-2]);
for(let c of new Set([...hot].map(i=>owner.get(i)))){
 let vals=[];for(let bits=0;bits<1<<c.length;bits++){
 let cost=0,L=[];for(let j=0;j<c.length;j++){let i=c[j],inB=!!((bits>>j)&1);if(inB)L.push(2*n+i);
 cost+=Number(i!==n-2&&(inB!==TS.has(i)))+Number(inB!==US.has(i));if(j&&inB!==!!((bits>>(j-1))&1))cost++;}
 if(cost+h<=4)vals.push([cost,L]);}
 if(!vals.length)return;axes.push(vals);
}
const base=[...T,...U.map(i=>n+i)];
function go(i,h,L){if(i===axes.length){submit(L);if(h<=1)for(let [c,B,k] of zeros)if(h+k<=4&&!c.some(v=>hot.has(v)))submit([...L,...B.map(x=>2*n+x)]);return;}
 for(const [k,B] of axes[i])if(h+k<=4)go(i+1,h+k,L.concat(B));}
go(0,h,base);
}
const mh=U=>{let S=new Set(U),h=0;for(let x of U){if(x!==0&&!S.has(mod(x-4)))h++;if(x!==n-4&&!S.has(mod(x+4)))h++;}return h;};
space([],[],0);for(let k=1;k<=4;k++){space([],pre(k),1);space([],suf(k),1);}
for(let k=1;k<=3;k++)for(let j=1;j+k<n;j++)space([],A.slice(j,j+k),2);
for(let a=1;a<=2;a++)for(let b=1;a+b<=3;b++)space([],pre(a).concat(suf(b)),2);
for(let j=1;j<n-1;j++){for(let v of [A[0],A[n-1]]){let U=[A[j],v]; if(mh(U)===3)space([],U,3);}}
for(let start=0;start<n;start++)for(let w=1;w<=Math.min(6,(n-1)/2);w++){
 let T=Array.from({length:w},(_,i)=>mod(start-2*i));
 space(T,[],2);
 for(let k=1;k<=Math.min(n-1,w+2);k++){space(T,pre(k),3);space(T,suf(k),3);}
 for(let U of [T,T.includes(n-2)?T.filter(i=>i!==n-2):T.concat(n-2)])if(mh(U)===2)space(T,U,4);
}
}
if(cuts.some(([,K])=>K.length<2))throw Error('minimum cut');
if(!repair)return {count:cuts.length,cutlist:cuts};
let by=new Map(),key=(a,b)=>a*M+b;
function acc(a,b,h,x){const k=key(a,b);if(!by.has(k))by.set(k,[]);by.get(k).push([h,x]);}
for(let [L,K] of cuts){
 const nc=K.length;if(nc<=2)acc(-1,-1,2-nc,L);
 if(nc<=3)for(let x of K)acc(-1,x,3-nc,L);
 if(nc===2){for(let x of K)for(let y=0;y<M;y++)if(y!==x){
  if(K.includes(y)&&y<x)continue;acc(Math.min(x,y),Math.max(x,y),K.includes(y)?2:0,L);}}
 else for(let a=0;a<nc;a++)for(let b=a+1;b<nc;b++)acc(K[a],K[b],4-nc,L);
}
let max=0,hist={},candMax=0;
for(let [key,other] of by){
 const s=key===-M-1?0:key<0?1:2;
 const list=[[2-s,[]],...other];
 candMax=Math.max(candMax,list.length);
 const bits=new Map();
 list.forEach(([r,L],i)=>{for(let x of L)bits.set(x,(bits.get(x)||0)|(1<<i));});
 const masks=new Set();
 const rows=[new Set(),new Set(),new Set()],used=[0,0,0],cols=new Set();for(const [v,b] of bits){const r=Math.floor(v/n);rows[r].add(b);used[r]++;cols.add(v%n);}
 for(let r=0;r<3;r++){if(used[r]<n)rows[r].add(0);for(let a of rows[r])for(let b of rows[r])if(a!==b)masks.add(a^b);}
 for(let x of cols){const b=[bits.get(x)||0,bits.get(n+x)||0,bits.get(2*n+x)||0];for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)if(b[i]!==b[j])masks.add(b[i]^b[j]);}
 let state=[0,0,0];list.forEach(([r],i)=>state[r]|=1<<i);
 function run(a,b,c,h){let l=a|b|c;if((l&(l-1))===0)return true;if(!h||pc(a)+pc(b)*(h+1)+pc(c)*(1+h+h*(h-1)/2)>1<<h)return false;
  for(let m of masks)if(run((a&~m)|(b&m),(b&~m)|(c&m),c&~m,h-1)&&run((a&m)|(b&~m),(b&m)|(c&~m),c&m,h-1))return true;
  return false;
 }
 let h=0;while(h<7&&!run(...state,h))h++;
 if(h>max)max=h;hist[h]=(hist[h]||0)+1;
 if(list.length>30)throw Error("mask width");
}
return {n,cuts:cuts.length,hist,max,candMax,states:by.size};}
function pc(x){x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24;}
let states=0,cuts=0,max=0;
for(let n=3;n<=623;n+=2){
 const x=odd(n,n<=5);
 if(x.max>4)throw Error(JSON.stringify(x));
 states+=x.states;cuts+=x.cuts;max=Math.max(max,x.candMax);
}
console.log({states,cuts,max});
if(states!==5666114||cuts!==735834||max!==7)throw Error("checksum");
```
