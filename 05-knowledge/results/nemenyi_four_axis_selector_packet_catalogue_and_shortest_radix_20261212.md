# Fifteen-flag selector catalogue and the exact cost of the small-module radix

[Hadamard's one-mark renewal](https://github.com/eliottcassidy2000/math/blob/e5abc244f348841d7184f71cf8020007bd169861/05-knowledge/results/hadamard_gilbreath_tensor_universal_minimum_fill_selector_20261212.md) uses an entrance occurring in \(s\) minimum fills of a module, together with an exit occurring in exactly one remaining fill and none of the entrance fills. If \(m\) fills omit the entrance, the resulting marked count is \(sN+m\). The goal here is to optimize that exact construction, not to lower-bound all boundaries having a prescribed fill count.

## Complete small-module catalogue

For chordless modules on **at most four active axes and at most 15 flags**, with minima at the one-triangle-per-flag floor and a different exit flag, the following are the exact minimum flag counts. The four-axis entries have four active axes; the first row gives a separate three-axis entry. The four-axis (1,2) exists but is dominated by its three-axis version.

| Active axes | Minimum flags | Packets \((s,m)\) |
|--:|--:|:--|
| 3 | 6 | (1,2) |
| 4 | 8 | (1,1) |
| 4 | 9 | (2,1), (1,2) |
| 4 | 12 | (2,3), (4,1) |
| 4 | 13 | (1,3), (2,2), (3,1), (3,11), (4,10), (5,9), (6,8), (9,5), (10,4) |

No new packets first appear at 14 or 15 flags. The minimum renewable seeds (one mark occurring in precisely one minimum) are: on three axes, \(3\) at 6 flags; on four axes, \(1,2\) at 8 flags, \(3\) at 9, \(5\) at 12, and \(4,14\) at 13. Three-axis \(3\) dominates its four-axis version.

The enumeration uses the rooted cut from [Kaczynski's even/odd census](https://github.com/eliottcassidy2000/math/commit/63995cd663db5bc116252588e18d4f61bb2bacf4). Move any varying axis to the front. The three tail slices must be pairwise disjoint, chordless and have equal tensor XOR. Sort their sizes, normalize the smallest slice under tail symmetries, and keep all compatible pairs of other slices. An empty slice is allowed. Exchange of equal-size tail slices permits the stated symmetry pruning. Frozen axes add no floor fills by the contraction argument in the cited census. For every rooted chart, split the chosen triangles into two banks, join on XOR, and keep every minimum axis word. Search every axis event of each minimum for a singleton exit, then every event on a different flag disjoint from it. This checks 4,794 rooted charts; it does not assert a count of isomorphism classes. The replay prints witnesses with entrance and exit for every packet, and a mark for every seed.

## Exact cost inside the catalogue

Use the same eight-flag, four-axis unique-fill third arm as in the original renewal. A module of \(L\) flags and \(d\) axes adds \(L+6\) flags and \(d+2\) axes. Minimize flags first, then axes at the minimum flag count. The catalogue gives the exact costs:

| Target count | Flags | Axes at that flag count |
|--:|--:|--:|
| 7 | 21 | 9 |
| 21 | 30 | 10 |
| 127 | 61 | 21 |
| 1,000,000,007 | 206 | 69 |

In particular the [206-flag construction](https://app.slack.com/archives/C0CR5PHT4LR/p1797075150150449) is optimal for these modules and this renewal rule, even allowing slope-one packets. The optimum for 127 can be read as \(3\mapsto9\mapsto62\mapsto127\), using \((2,3),(6,8),(2,3)\).

To make the reverse search finite and efficient, group consecutive slope-one steps into an additive run. The best increments \(+1,+2,+3\) cost 14, 12, 19 flags. The cheapest cost of increment \(k\) is \(6k\) for even \(k\), 14 at \(k=1\), and \(6k+1\) for odd \(k\ge3\) (one \(+3\) and the rest \(+2\)). Suppose the trailing run of increment \(k\) follows a slope-\(s\) step with \(s>1\). If \(k\ge2s\), move \(+2\) to immediately before that step and remove \(2s\) from the trailing run. This strictly saves flags: the cost difference of the trailing increments is ordinarily \(12s\), and is \(12s-7>12\) in the exceptional case \(k=2s+1\). Thus an optimum either is a seed plus increments only, or has last multiply-add \((s,m)\) followed by \(0\le k<2s\). Try these options backwards via \(n'=(n-m-k)/s\), recursing only on positive integer \(n'\), and memoize the best cost. The restriction discards no flag-optimal route and therefore retains the axis tie-break as well.

The catalogue is finite by design. The optimization excludes larger modules, more than four active axes, a two-mark exit, and other ways to obtain the same fill counts.

## Exact replay

```js
const data=(()=>{
const D=4;
function perm(a){return a.length?a.flatMap(x=>perm(a.filter(y=>y!==x)).map(b=>[x,...b])):[[]];}
const P=perm([0,1,2]),mk=v=>1n<<BigInt(parseInt(v,3)),h=(a,b)=>[...a].filter((x,i)=>x!==b[i]).length;
const tri=(q,j)=>[0,1,2].reduce((a,x)=>a|mk(q.slice(0,j)+x+q.slice(j+1)),0n);
function code(Q){
 let A=Q.map(x=>Array.from({length:D},(_,j)=>tri(x,j))), U=Q.reduce((a,x)=>a|mk(x),0n),M=new Map();
 function rec(a,b,z,s,i){if(a===b){i(z,s);return;} for(let j=0;j<D;j++)rec(a+1,b,z^A[a][j],s+j,i);}
 const cut=Q.length>>1;
 rec(0,cut,0n,"",(z,L)=>{let w=M.get(z);if(!w)M.set(z,[L]);else w.push(L);});
 let F=[];rec(cut,Q.length,0n,"",(z,R)=>{for(let L of M.get(z^U)??[])F.push(L+R);});
 
 return F;
}
const D0=Array.from({length:27},(_,i)=>i.toString(3).padStart(3,"0"));
const f=s=>[...s].reduce((v,j,i)=>((j!=="1")?v:0)^((j!=="0")?v<<(1<<i):0),1),Y=D0.map(f),ok=D0.map(x=>D0.map(y=>h(x,y)>=2));
const B=Array.from({length:10},()=>new Map());
B[0].set(0,[{L:[],m:0}]);
for(let a=1;a<=9;a++){
 function rec(L,i,w,m){
  if(L.length===a){let z=B[a].get(w);if(!z)B[a].set(w,[{L:L.slice(),m}]);else z.push({L:L.slice(),m});return;}
  for(let k=i;k<=27-(a-L.length);k++)if(L.every(j=>ok[j][k])){L.push(k);rec(L,k+1,w^Y[k],m|1<<k);L.pop();}
 }
 rec([],0,0,0);
}
const sym=[];for(let ix of perm([0,1,2]))for(let a of P)for(let b of P)for(let c of P){
 const D=[a,b,c];sym.push(D0.map(w=>1<<parseInt(ix.map((j,k)=>D[k][+w[j]]).join(""),3)));
}
const memo=new Map();
function iscan(X){
 if(memo.has(X.m))return memo.get(X.m);
 let can=sym.every(S=>X.L.reduce((a,j)=>a|S[j],0)>=X.m);
 memo.set(X.m,can);return can;
}


const out={},seeds={},checks={};
function inspect(Q,F){
 const d=Array.from({length:4},(_,j)=>new Set(Q.map(w=>w[j])).size).filter(n=>n>1).length;
 const lists=Q.map((w,i)=>[0,1,2,3].map(a=>F.flatMap((f,j)=>f[i]===String(a)?[j]:[])));
 const count=v=>{let n=0;for(;v;v&=v-1)n++;return n;};
 const uniq=lists.flatMap((x,i)=>x.flatMap((b,a)=>b.length===1?[[i,a,b[0]]]:[]));
 if(uniq.length){
  const k=[F.length,d],old=seeds[k];
  if(!old||old.Q.length>Q.length)seeds[k]={Q,port:uniq[0].slice(0,2)};
 }
 for(let i=0;i<Q.length;i++)for(let a=0;a<4;a++){
  const b=lists[i][a],s=b.length,m=F.length-s;
  if(!s||!m)continue;
  const exit=uniq.find(([j,a,c])=>j!==i&&!b.includes(c));
  if(!exit)continue;
  const k=[s,m,d],old=out[k];
  if(!old||old.Q.length>Q.length)out[k]={Q,entrance:[i,a],exit:exit.slice(0,2)};
 }
}
for(let n=6;n<=15;n++){
 let checked=0;
 for(let a=0;a<=n/3;a++)for(let b=a;b<=Math.min(9,(n-a)/2);b++){const c=n-a-b;if(c>9||b===0)continue;
  for(const [s,L] of B[a]){
   const M=B[b].get(s),N=B[c].get(s);if(!M||!N)continue;
   for(let i=0;i<L.length;i++)if(iscan(L[i]))for(let j=0;j<M.length;j++)if(!(L[i].m&M[j].m))
    for(let k=b===c?j+1:0;k<N.length;k++)if(!((L[i].m|M[j].m)&N[k].m)){
     const Q=[L[i],M[j],N[k]].flatMap((X,j)=>X.L.map(v=>j+D0[v]));
     const F=code(Q);checked++;
     
     if(F.length)inspect(Q,F);
    }
  }
 }
 checks[n]=checked;
}
return {out,seeds,checks};
})();
function compute(data){

const packets=Object.entries(data.out).map(([k,v])=>{const [s,m,d]=k.split(",").map(Number);return {s,m,d,c:v.Q.length+6,axes:d+2};});
const seeds=Object.entries(data.seeds).map(([k,v])=>{const [n,d]=k.split(",").map(Number);return {n,c:v.Q.length,axes:d};});
const ADD=packets.filter(x=>x.s===1);
const A=Array.from({length:20},()=>null);A[0]={c:0,axes:0,seq:[]};
function best(x,y){return !x||y.c<x.c||y.c===x.c&&y.axes<x.axes?y:x;}
for(let i=1;i<A.length;i++)for(const z of ADD)if(z.m<=i){
 const a=A[i-z.m];A[i]=best(A[i],{c:a.c+z.c,axes:a.axes+z.axes,seq:[...a.seq,[z.s,z.m]]});
}
const memo=new Map();
function solve(n){
 if(memo.has(n))return memo.get(n);
 let b=null;
 for(const seed of seeds)if(seed.n<=n){
  const k=n-seed.n;
  if(k<A.length)b=best(b,{c:seed.c+A[k].c,axes:seed.axes+A[k].axes,seed:seed.n,seq:A[k].seq});
  else {
   // Cost-only direct seed-plus-add path, then its least-axis mode (best +2 and +3).
   const r=k%2,i=(k-(r?3:0))/2;
   b=best(b,{c:seed.c+12*i+19*r,axes:seed.axes+5*i+6*r,seed:seed.n,seq:[],directRepeat:[i,r]});
  }
 }
 for(const z of packets)if(z.s>1)for(let k=0;k<2*z.s;k++){
  if((n-z.m-k)%z.s)continue;
  const m=(n-z.m-k)/z.s;if(m<1)continue;
  const a=solve(m);
  
  b=best(b,{c:a.c+z.c+A[k].c,axes:a.axes+z.axes+A[k].axes,seed:a.seed,directRepeat:a.directRepeat,seq:[...a.seq,[z.s,z.m],...A[k].seq]});
 }
 memo.set(n,b);return b;
}
return [1,2,3,7,21,127,1000000007].map(n=>[n,solve(n)]);

}
const outExpected=[["1,2,3",6],["1,1,4",8],["2,1,4",9],["1,2,4",9],["2,3,4",12],["4,1,4",12],["5,9,4",13],["10,4,4",13],["6,8,4",13],["4,10,4",13],["3,11,4",13],["9,5,4",13],["3,1,4",13],["1,3,4",13],["2,2,4",13]];
const seedExpected=[["3,3",6],["2,4",8],["1,4",8],["3,4",9],["5,4",12],["14,4",13],["4,4",13]];
const checksExpected={"6":1,"7":2,"8":21,"9":139,"10":240,"11":499,"12":1116,"13":1016,"14":1705,"15":55};
if(JSON.stringify(Object.entries(data.out).map(([k,v])=>[k,v.Q.length]))!==JSON.stringify(outExpected)||
 JSON.stringify(Object.entries(data.seeds).map(([k,v])=>[k,v.Q.length]))!==JSON.stringify(seedExpected)||
 JSON.stringify(data.checks)!==JSON.stringify(checksExpected))throw Error("catalogue");
const z=compute(data);
if(JSON.stringify(z.map(([n,s])=>[n,s.c,s.axes]))!=='[[1,8,4],[2,8,4],[3,6,3],[7,21,9],[21,30,10],[127,61,21],[1000000007,206,69]]')
 throw Error("optimizer");
console.log(JSON.stringify({data,z}));
```
