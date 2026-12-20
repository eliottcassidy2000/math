# Five row-161 cones are already binary at birth under every optimal replacement panel

**FINITE-EXACT.** The [four optimal seven-test final-prefix panels](https://github.com/eliottcassidy2000/math/blob/762d07692d927e1f94edba36970557ce82f6e67e/research/hadamard-gilbreath-two-million-row161-optimal-replacement-panels.md) each force the value zero in row-161 cells 733581, 1094274, 1094275, 1319782 and 1319814 using only the bands and parities *through the last input of each cone*. This is an online statement about five named outputs, not a census of all intermediate cuts. No raw magnitudes or endpoints are supplied.

There is a strict distinction between the panels' output and endpoint decisions. At zero-based cell 1094274, the output is born at gap count 1,094,436. Using 7 forces the endpoint 17,052,149. Using 23, 41 or 47 instead still permits 17,052,161, which lives through 1,094,439 (three more appends). **Both endpoints permit only zero at birth.** The same phenomenon happens one column to the right, where the second endpoint remains alive for two more appends. By contrast, the [inherited ten-panel](https://github.com/eliottcassidy2000/math/blob/5e18c1ea79ebda2cacf39e6e9e211b0694a3028d/research/shannon-gilbreath-two-million-exact-six-pair-omission-graph.md) already permits 0 or 2 at the first cell *conditional even on the true endpoint*. The thirteen-test augmentation gives the same two zero-valued endpoints but lets the alias live only through 1,094,438.

## Endpoint-conditioned replay

Compute forward states. For each reachable state at the cone's right end, run a backward pass only over the local cone and the nearest preceding forward singleton. This factors compatible prefixes at singleton layers without looking at any band after birth. Use the entire word for each block as one variable and fold the cone with a shared multiway decision diagram. Separately measure each endpoint's furthest continuation by backwards maximum on the layered graph; it does not affect the set of values at birth. This is the endpoint-conditioned form of the [moving-cut lifetime card](https://github.com/eliottcassidy2000/abstract-structures/blob/2ddb5e6a12fee08fddb5d908dc53a35925c56069/abstract-concepts/moving-cut-dead-branch-lifetime.md).

Here each triple is `[absolute endpoint, last viable cut (capped at 1320180), possible outputs at birth]`. Panel labels 7,23,41,47 add that test to {3,5,11,13,61,151}; 1409 labels the original ten, 11409 their augmentation.

```js
const expected = {"7":[[733581,[[11116571,1320180,[0]]]],[1094274,[[17052149,1320180,[0]]]],[1094275,[[17052151,1320180,[0]]]],[1319782,[[20831533,1320180,[0]]]],[1319814,[[20832079,1320180,[0]]]]],"23":[[733581,[[11116571,1320180,[0]]]],[1094274,[[17052149,1320180,[0]],[17052161,1094439,[0]]]],[1094275,[[17052151,1320180,[0]],[17052163,1094439,[0]]]],[1319782,[[20831533,1320180,[0]]]],[1319814,[[20832079,1320180,[0]]]]],"41":[[733581,[[11116571,1320180,[0]]]],[1094274,[[17052149,1320180,[0]],[17052161,1094439,[0]]]],[1094275,[[17052151,1320180,[0]],[17052163,1094439,[0]]]],[1319782,[[20831533,1320180,[0]]]],[1319814,[[20832079,1320180,[0]]]]],"47":[[733581,[[11116571,1320180,[0]]]],[1094274,[[17052149,1320180,[0]],[17052161,1094439,[0]]]],[1094275,[[17052151,1320180,[0]],[17052163,1094439,[0]]]],[1319782,[[20831533,1320180,[0]]]],[1319814,[[20832079,1320180,[0]]]]],"1409":[[733581,[[11116567,733747,[0]],[11116571,1320180,[0]]]],[1094274,[[17052149,1320180,[0,2]],[17052161,1094438,[0,2]]]],[1094275,[[17052151,1320180,[0,2]],[17052163,1094438,[0,2]]]],[1319782,[[20831533,1320180,[0,2]],[20831537,1320180,[0]]]],[1319814,[[20832079,1320180,[0,2,4,6,8]]]]],"11409":[[733581,[[11116571,1320180,[0]]]],[1094274,[[17052149,1320180,[0]],[17052161,1094438,[0]]]],[1094275,[[17052151,1320180,[0]],[17052163,1094438,[0]]]],[1319782,[[20831533,1320180,[0]]]],[1319814,[[20832079,1320180,[0]]]]]};
function build(){function fixture(N){let S=new Uint8Array(Math.ceil(2*N*Math.log(2*N))),P=[];for(let p=2;p<S.length&&P.length<N+2;p++)if(!S[p]){P.push(p);for(let k=p*p;k<S.length;k+=p)S[k]=1}if(P.length!==N+2)throw Error("sieve");const raw=Uint8Array.from({length:N},(_,i)=>(P[i+2]-P[i+1])/2),lo=raw.map(x=>x<3?x:3+4*Math.floor((x-3)/4)+((x-3)&1)),hi=lo.map(x=>x<3?x:x+2);return {P,raw,lo,hi};}

function inspect(Q,N,D){
 const {P,lo,hi}=fixture(N),M=new Uint8Array(3+2*hi.reduce((a,b)=>a+b,0)+1).fill(1);
 for(let q of Q)for(let k=2*q;k<M.length;k+=q)M[k]=0;
 let base=3,L=[Int32Array.of(0)],positions=[3],width=1;
 for(let t=0;t<N;t++){
   base+=2*lo[t];positions.push(base);let u=hi[t]>lo[t],a=[];
   for(let k of L[t]){if(a.at(-1)!==k&&M[base+4*k])a.push(k);if(u&&M[base+4*(k+1)])a.push(k+1)}
   L.push(Int32Array.from(a));width=Math.max(width,a.length);
 }
 let live=new Set(L[N]),gap=new Int32Array(N+1),cert=new Uint8Array(N+1);cert[N]=1;let sets=new Array(N+1);sets[N]=Int32Array.from(live);
 for(let t=N-1;t>=0;t--){
  let next=new Set, u=hi[t]>lo[t];
  for(let k of L[t])if(live.has(k)||(u&&live.has(k+1)))next.add(k);
  cert[t]=+(next.size===L[t].length);sets[t]=Int32Array.from(next);live=next;
 }
 let maxLag=0,witness=-1,previous=0,counts=0,stat={},debt=0;
 for(let i=0;i<=N;i++){
  if(cert[i]){previous=i;if(i>=D)counts++;} 
  gap[i]=i-previous;
  if(i>=D){stat[gap[i]]=(stat[gap[i]]??0)+1;debt+=gap[i];if(gap[i]>maxLag){maxLag=gap[i];witness=i;}}
 }
 return {N,D,p:P.at(-1),counts,stat,maxLag,witness,cut:witness-maxLag,prime:P[witness+1],debt,width,terminal:L[N].map(k=>positions[N]+4*k),cert,gap,L,sets,lo,hi,positions};
}
return inspect;}

function life(a,j,H){
 const {N,L,lo,hi}=a,end=j+H+1,beg0=j;
 let beg=beg0;while(L[beg].length!==1)beg--;
 let next=new Int32Array(L[N].length).fill(N);
 for(let t=N-1;t>=end;t--){
  let later=L[t+1], d=(hi[t]!==lo[t]), old=next;
  next=Int32Array.from(L[t],k=>Math.max(t,old[later.indexOf(k)]??t,d?(old[later.indexOf(k+1)]??t):t));
 }
 function hot(goal){
  const S=Array(end-beg+1);
  S[end-beg]=[goal];
  for(let t=end-1;t>=beg;t--){
   let q=S[t+1-beg];S[t-beg]=[...L[t]].filter(k=>q.includes(k)||(hi[t]!==lo[t]&&q.includes(k+1)));
  }
  let arr=[], nodes=[],child=[],memo=new Map(), inter=new Map();
  const make=(t,c)=>{if(c.every(i=>i===c[0]))return c[0];let key=t+":"+c; if(inter.has(key))return inter.get(key);let i=nodes.length;nodes.push(t);child.push(c);inter.set(key,i);return i;};
  function diff(x,y){
   if(x===y)return -1;if(x<0&&y<0)return ~Math.abs(x-y);
   if(x>y)[x,y]=[y,x];let key=(x+256)*1048576+(y+256);
   if(memo.has(key))return memo.get(key);
   if(y>1048320)throw Error("IDs");
   let t=Math.min(nodes[x]??Infinity,nodes[y]??Infinity), c=nodes[x]===t?child[x]:child[y];
   const v=make(t,c.map((_,i)=>diff(nodes[x]===t?child[x][i]:x,nodes[y]===t?child[y][i]:y)));memo.set(key,v);return v;
  }
  for(let s=beg;s<end;){
   let e=s+1;while(S[e-beg].length!==1)e++;
   let paths=[];
   function walk(t,k,w){
    if(t===e){paths.push(w);return}
    if(S[t+1-beg].includes(k))walk(t+1,k,w.concat(lo[t]));
    if(hi[t]!==lo[t]&&S[t+1-beg].includes(k+1))walk(t+1,k+1,w.concat(hi[t]));
   }
   walk(s,S[s-beg][0],[]);
   if(!paths.length)throw Error("empty");
   for(let t=Math.max(s,j);t<e;t++)arr.push(make(s,paths.map(w=>~w[t-s])));
   s=e;
  }
  if(arr.length!==H+1)throw Error("len");
  for(let t=0;t<H;t++){for(let i=0;i<arr.length-1;i++)arr[i]=diff(arr[i],arr[i+1]);arr.pop()}
  let R=new Set, seen=new Set;
  function app(x){if(x<0)R.add(~x);else if(!seen.has(x)){seen.add(x);child[x].forEach(app)}}
  app(arr[0]);return [...R].sort((a,b)=>a-b);
 }
 return [...L[end]].map((g,i)=>[a.positions[end]+4*g,next[i],hot(g)]);
}
const buildGraph=build(), ten=[3,5,13,43,47,67,193,761,1223,1409];
for(const k of [7,23,41,47,1409,11409]){
 const q=k<100?[3,5,11,13,61,151,k]:k===1409?ten:[...ten,11,61,151];
 const g=buildGraph(q,1320180,1094400);
 const R=[733581,1094274,1094275,1319782,1319814].map(j=>[j,life(g,j,161)]);
 if(JSON.stringify(R)!==JSON.stringify(expected[k]))throw Error(k);
}
```
