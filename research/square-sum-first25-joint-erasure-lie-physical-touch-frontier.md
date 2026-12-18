# Joint erasures and a lie on the first-25 square-sum paths

The [adaptive one-fault budgets](https://github.com/eliottcassidy2000/math/blob/b2fba487f1bd655edec8a0f05ae21cbb7de70ecb/research/heraclitus-first25-adaptive-physical-edge-touch-budgets.md) separate known erasures from wrong returns, and bound touches to each physical edge per realized branch. Keep that model, including queries of at most two edge bits and no repeated query on a branch. Now allow **both** up to e erased returns and one wrong non-erased return.

For **0≤e≤7**, the optimum is exactly

    worst-case queries = 7 + e
    maximum physical touches per edge = ceil((e+3)/2).

Both minima hold on the same tree. The e=0 result is the inherited theorem; the new rows are:

| Erasures plus one wrong answer | Queries | Touch cap |
|---:|---:|---:|
| 1 | 8 | 2 |
| 2 | 9 | 3 |
| 3 | 10 | 3 |
| 4 | 11 | 4 |
| 5 | 12 | 4 |
| 6 | 13 | 5 |
| 7 | 14 | 5 |

These are budgets for identifying one hidden member of the ten actual square-sum Hamiltonian paths. They are not attainment counts for tournaments.

## Two lower bounds, valid at every e

Erase the first e queries. There must still be at least seven binary queries: with six available, each of the ten paths has seven possibilities (no lie, or a lie in one of six positions), and the ten sets of transcripts must be disjoint. Padding with dummy trailing questions leaves this argument valid for trees that stop early. Since 70>64, six is not enough.

For touches, use the two actual paths whose sets differ at exactly two physical edges. If the edge cap is c, there are at most 2c queries that distinguish them along any branch: a distinguishing XOR touches an odd number of their differing edges. An adversary builds a common transcript by erasing the first e distinguishing queries (or all of them if there are fewer), then splitting at most two remaining distinctions between the two paths. That uses at most one lie against each and answers all non-distinguishing questions truthfully. The branch is well defined even with feedback. Thus if 2c≤e+2 there is no decoder at any query budget. This explains the staircase in the table and does not rely on packing a fixed bank.

## Exact adaptive replay

The path census starts at the unique degree-one vertex 18. The solver holds separate bitsets of candidates with the lie unused or already used. When a question erases, neither set changes, but the query spends its physical touches. Search orders legal separating questions by the difference of their remaining transcript weights; this ordering is not part of the correctness argument. The verifier separately traverses the produced tree for every actual path, every eligible erased-query branch, and every one-lie branch. It verifies physical budgets and exact leaf identity. No completeness of the search is used in the lower bounds.

```js
const MAX=7;

const G=(a,b)=>b?G(b,a%b):a, E=[], A=Array.from({length:26},()=>[]);
for(let b=2;b<=25;b++)for(let a=1;a<b;a++)if([4,9,16,25,36,49].includes(a+b)){
 const i=E.length;E.push([a,b,G(a,b)]);A[a].push([b,i]);A[b].push([a,i]);
}
const paths=[];
function dfs(x,S,F,d){
 if(d===25){paths.push(F);return;}
 for(const [y,i] of A[x])if(!(S&(1<<y)))dfs(y,S|(1<<y),F|(1n<<BigInt(i)),d+1);
}
dfs(18,1<<18,0n,1);
if(paths.length!==10)throw Error("paths");
const ix=E.map((e,i)=>i).filter(i=>new Set(paths.map(f=>f>>BigInt(i)&1n)).size>1);
const word=f=>ix.reduce((a,i,j)=>a|(Number(f>>BigInt(i)&1n)<<j),0);
const W=paths.map(word),P=[];
for(let i=0;i<W.length;i++)for(let j=0;j<i;j++)P.push([i,j,W[i]^W[j]]);
const pc=x=>{let k=0;for(;x;x&=x-1)k++;return k};




const qs=[],M=1023;
for(let i=0;i<ix.length;i++)for(let j=i;j<ix.length;j++){
 const q=(1<<i)|(1<<j);let w=W.reduce((s,x,k)=>s|((pc(x&q)%2)<<k),0);
 if(w&1)w^=M;
 if(w!==M)qs.push([q,w]);
}
function plus(count,q){return count.map((s,i)=>s|(i===0?q:count[i-1]&q));}
function weight(a,b,k,e){return pc(a)*(k+1-e)+pc(b);}
function solve(A,B,k,e,c,used){
 if(pc(A|B)<=1)return [];
 if(k<=e||weight(A,B,k,e)>2**(k-e))return null;
 const options=[];
 for(let i=0;i<qs.length;i++){
  const [q,w]=qs[i];if((q&c.at(-1))||used.includes(i))continue;
  const ay=A&w,an=A&~w,by=(B&w)|an,bn=(B&~w)|ay;
  if(((A|B)&w)===0||((A|B)&~w)===0)continue;
  const vy=weight(ay,by,k-1,e),vn=weight(an,bn,k-1,e);
  if(Math.max(vy,vn)>2**(k-1-e))continue;
  options.push([Math.abs(vy-vn)*10+pc(q),i,q,w,ay,an,by,bn,vy>=vn]);
 }
 options.sort((x,y)=>x[0]-y[0]);
 for(const [pr,i,q,w,ay,an,by,bn,yFirst] of options){
  const p=plus(c,q),S=[...used,i];let y,n,z=[];
  if(e){z=solve(A,B,k-1,e-1,p,S);if(!z)continue;}
  if(yFirst){
   y=solve(ay,by,k-1,e,p,S);if(!y)continue;
   n=solve(an,bn,k-1,e,p,S);if(!n)continue;
  }else{
   n=solve(an,bn,k-1,e,p,S);if(!n)continue;
   y=solve(ay,by,k-1,e,p,S);if(!y)continue;
  }
  return [i,y,n,z];
 }
 return null;
}
// Independent verifier: run the tree against each real path and every legal fault pattern.
function attest(T,k,e,cap,f,lie=1,used=new Set(),touch=new Uint8Array(ix.length)){
 if(!T.length){if(!T.includes(f))throw Error("missing decoder leaf");return;}
 if(T.length===1){if(T[0]!==f)throw Error("wrong candidate");return;}
 const [i,y,n,z]=T,[q,w]=qs[i];
 if(k<1||used.has(i)||pc(q)>2||pc(q)===0)throw Error("bank");
 touch=touch.slice();
 for(let j=0;j<ix.length;j++)if(q>>j&1)if(++touch[j]>cap)throw Error("cap");
 used=new Set([...used,i]);
 const a=w>>f&1;
 attest(a?y:n,k-1,e,cap,f,lie,used,touch);
 if(lie)attest(a?n:y,k-1,e,cap,f,0,used,touch);
 if(e)attest(z,k-1,e-1,cap,f,lie,used,touch);
}
function label(T,A=M,B=0){
 if(!T.length){const u=A|B;if(pc(u)>1)throw Error("leaf");return [u?31-Math.clz32(u):-1];}
 const [i,y,n,z]=T,w=qs[i][1],ay=A&w,an=A&~w;
 return [i,label(y,ay,(B&w)|an),label(n,an,(B&~w)|ay),z.length?label(z,A,B):((pc(A|B)<=1)?label(z,A,B):[pc(A|B)===1?31-Math.clz32(A|B):-1])];
}
if(pc(W[0]^W[2])!==2)throw Error("hard pair");
for(let e=1;e<=MAX;e++){
 const cap=Math.ceil((e+3)/2),k=7+e,T=solve(M,0,k,e,Array(cap).fill(0),[]);
 if(!T)throw Error("search");
 const Z=label(T);
 for(let f=0;f<10;f++)attest(Z,k,e,cap,f);
}

```
