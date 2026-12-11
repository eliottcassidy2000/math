# The isolated four-killer cyclic cover stabilizes exactly at length 43

For the fixed pattern {0,7,11,15}, let C(N) be the minimum number of translates covering the N-clock. This advances [Euclid's period-19 law beginning at N=900](https://app.slack.com/archives/C0CR5PHT4LR/p1796976951363299). Its **sharp eventual onset is 43**: for every N>=43,

    C(N)=(5N+E[N mod 19])/19,
    E=(0,52,28,4,56,32,8,60,36,12,45,40,16,30,44,20,15,48,24).

The same recurrence fails at 42. This is the isolated middle Walsh obligation, not the simultaneous four- and six-killer bank.

## The second mean is 17/57

A cyclic cover is a closed walk in the 15-bit register, appending b=1 for a start and allowing b=0 only if an old bit at age 6, 10 or 14 is one. The ground 19-cycle has five starts. The integer potential with edge cost 19b-5 proves nonnegative reduced costs. Delete the ground cycle's 19 states. A stronger integer potential in that induced graph uses edge cost **57b-17**, and reaches stability after 82 synchronous rounds. A 57-cycle with seventeen starts avoids the ground states (the replay gives its word), so the new density bound is exact for avoiding walks, not just an improved feasible potential.

## Find the least excess at each length residue

We independently reproduced the displayed E table. Lift the full register by length modulo 19 and minimize reduced cost then length from ground state 4681 to itself in each residue. All witnesses have length at most 36. Any closed walk that meets the ground cycle can be converted to one based at 4681 by adding one zero-reduced-cost ground circuit and rotating the starting point. This preserves its length residue and reduced cost. Conversely, pad every minimizing witness by whole ground circuits. Thus the formula is exact among walks that meet the ground cycle, at every N>=36.

A competitor would have to avoid the ground and have at most C_*(N)-1 starts, where C_* is the displayed formula. The stronger potential requires

    57(C_*(N)-1) >= 17N,   or equivalently   2N <= 3(E[N mod 19]-19).

Beyond 42 the only possible exception is 45, when a competitor would use at most 14 starts. An exact small set-cover search excludes it: translate a chosen start to zero, branch on an uncovered target with the fewest eligible antecedents, and in each branch designate the first chosen antecedent in the chosen order. For pruning, four targets per remaining start, the sum of largest available gains, and a disjoint family of antecedent sets each give safe lower bounds. The memoization records only exhausted subproblems. At 45 the search exhausts 22,714 nonterminal nodes. At 42 an explicit 13-start cover exists, while the formula would require 14; since 61 already obeys the formula, the recurrence C(N+19)=C(N)+5 also fails at N=42. Both onsets are therefore sharp.

## Exact replay

```js

const N=1<<15,M=N-1,mask=(1<<6)|(1<<10)|(1<<14);
const word="0000001001001001001",S=new Set();
let anchor=0;
for(let j=0;j<2*word.length;j++){
 const b=Number(word[j%word.length]);
 if(j>=word.length){if(!b&&!(anchor&mask))throw Error("bad ground");S.add(anchor);}
 anchor=((anchor<<1)|b)&M;
}
if(word.length!==19||S.size!==19||!S.has(anchor))throw Error("ground");
function pot(L,R,avoid){
 let v=new Int32Array(N),w=new Int32Array(N),iters=0;
 for(;;){
   w.set(v);let k=0;
   for(let a=0;a<N;a++)if(!avoid||!S.has(a))for(let b=0;b<2;b++)if(b||(a&mask)){
     const z=((a<<1)|b)&M;if(avoid&&S.has(z))continue;
     const c=v[a]+L*b-R;if(c<w[z]){w[z]=c;k++;}
   }
   if(!k)return {v,iters};
   [v,w]=[w,v];if(++iters>100)throw Error("not stable");
 }
}
const P=pot(19,5,false),Q=pot(57,17,true);
const V=19*N,INF=1e9,d=new Int32Array(V),len=new Int32Array(V);d.fill(INF);len.fill(INF);
const heap=[];
function before(a,b){return a[0]<b[0]||a[0]===b[0]&&a[1]<b[1];}
function push(x){let j=heap.length;while(j){const p=(j-1)>>1;if(!before(x,heap[p]))break;heap[j]=heap[p];j=p;}heap[j]=x;}
function pop(){const r=heap[0],x=heap.pop();if(heap.length){let j=0;while(2*j+1<heap.length){let p=2*j+1;if(p+1<heap.length&&before(heap[p+1],heap[p]))p++;if(!before(heap[p],x))break;heap[j]=heap[p];j=p;}heap[j]=x;}return r;}
const start=19*anchor;d[start]=len[start]=0;push([0,0,start]);
let done=new Set(),nodes=0;
while(heap.length&&done.size<19){
 const [e,l,i]=pop();if(e!==d[i]||l!==len[i])continue;
 let a=i/19|0,r=i%19;
 if(a===anchor)done.add(r);
 nodes++;
 for(let b=0;b<2;b++)if(b||a&mask){
  const z=((a<<1)|b)&M,j=19*z+(r+1)%19,c=19*b-5+P.v[a]-P.v[z];
  if(c<0)throw Error("reduced");
  const E=e+c,L=l+1;
  if(E<d[j]||E===d[j]&&L<len[j]){d[j]=E;len[j]=L;push([E,L,j]);}
 }
}
const tab=Array.from({length:19},(_,i)=>[d[start+i],len[start+i]]);
if(done.size!==19)throw Error("lift");
if(String(tab.map(x=>x[0]))!=="0,52,28,4,56,32,8,60,36,12,45,40,16,30,44,20,15,48,24"||Math.max(...tab.map(x=>x[1]))!==36||Q.iters!==82)throw Error('table');

function solve(n,k){
 const f=(x)=>(x%n+n)%n, B=Array.from({length:n},(_,i)=>1n<<BigInt(i)),U=(1n<<BigInt(n))-1n;
 const K=[0,7,11,15], T=B.map((_,i)=>K.reduce((a,j)=>a|B[f(i+j)],0n)), A=B.map((_,i)=>K.reduce((a,j)=>a|B[f(i-j)],0n));
 const loc=new Map(B.map((x,i)=>[x,i]));
 function ct(x){let r=0;for(;x;x&=x-1n)r++;return r;}
 let calls=0;const cache=new Map();
 function go(un,avail,left,S){
  if(!un)return S;
  calls++;
  const total=ct(un);if(!left||total>4*left)return false;
  let z0=0n,n0=10,m0=-1, pool=[];
  for(let s=un;s;s&=s-1n){
   const i=loc.get(s&-s),z=A[i]&avail,t=ct(z);
   if(!t)return false;
   pool.push([t,z]);
   if(t<=n0){
    let gain=0,m=0;
    for(let r=z;r;r&=r-1n){const x=ct(T[loc.get(r&-r)]&un);gain+=x;m=Math.max(m,x);}
    if(t<n0||gain<m0){n0=t;z0=z;m0=gain;}
   }
  }
  if(n0===1){const i=loc.get(z0);return go(un&~T[i],avail&~z0,left-1,S|z0);}
  pool.sort((a,b)=>a[0]-b[0]);let used=0n,c=0;
  for(const [,z] of pool)if(!(z&used)){used|=z;if(++c>left)return false;}
  let q=0;const counts=[0,0,0,0,0];
  for(let s=avail;s;s&=s-1n){
    const i=loc.get(s&-s),g=ct(T[i]&un);if(g)counts[g]++;else avail&=~B[i];
  }
  for(let j=4,i=left;j&&i;j--){const a=Math.min(i,counts[j]);q+=a*j;i-=a;}
  if(q<total)return false;
  const key=(un<<BigInt(n))|avail;
  if((cache.get(key)??-1)>=left)return false;
  let order=[];for(let s=z0;s;s&=s-1n){const i=loc.get(s&-s);order.push([i,ct(T[i]&un)]);}
  order.sort((a,b)=>b[1]-a[1]);
  for(const [i,_] of order){
   const x=go(un&~T[i],avail&~B[i],left-1,S|B[i]); if(x!==false)return x;
   avail&=~B[i];
  }
  cache.set(key,left);return false;
 }
 const r=go(U&~T[0],U^1n,k-1,1n);return {n,k,calls,result:typeof r==="bigint"?B.map((e,i)=>r&e?i:-1).filter(x=>x>=0):r};
}

const M43=n=>{const [E,l]=tab[n%19],k=(5*n+E)/19;
 return {w:k,safe:n>=l&&57*(k-1)<17*n};};
for(let n=43;n<=62;n++)if(n!==45&&!M43(n).safe)throw Error("threshold");
if(2*63<=3*(Math.max(...tab.map(a=>a[0]))-19))throw Error("tail");
const a45=solve(45,14);if(a45.result!==false||a45.calls!==22714)throw Error("45");
const w42=[0,2,3,9,19,20,21,22,23,25,32,39,41];
if(new Set(w42.flatMap(x=>[0,7,11,15].map(y=>(x+y)%42))).size!==42)throw Error("42");
const g="010010000000001101101001000001100000100101100000000011010";
let X=0;
for(let i=0;i<g.length*2;i++){
 const b=+g[i%g.length];if(i>=g.length&&(S.has(X)||(!b&&!(X&mask))))throw Error("avoid");
 X=((X<<1)|b)&M;
}
if(g.length!==57||[...g].filter(x=>x==="1").length!==17)throw Error("density");
console.log({tab,nodes,threshold:43,a45});

```
