# A 41-guard cap-144 plan must leave the known bank by at least five choices

Freeze [Heraclitus's 42-prime CRT bank](https://github.com/eliottcassidy2000/math/blob/c058e7db09fe75033989f28a69abd64cb1c24ba4/research/heraclitus-gilbreath-cap144-42-prime-crt-guard-bank.md) for the sharp twelve-site word, after the mandatory holes at 3,5,7. A plan of at most 41 extra guards must omit or change **at least five** of its (prime,residue) choices. Dropping any d of those choices, for 1≤d≤4, and trying to replace them with at most d−1 guards always fails. Tested drop counts are 42, 861, 11,480, 111,930. The [global bracket remains 40–42](https://github.com/eliottcassidy2000/math/blob/3a9849bd0325db4cc6e29d2f6a189f0612d51c71/research/gilbreath-cap144-rainbow-matching-guard-budget-40-42.md); this only excludes a local repair of the explicit upper bank.

## Search rule

Encode the original guards covering each unmarked site as a bit mask. For a proposed deletion set, a site has become uncovered exactly when its original mask is contained in that deletion set. At each recursion stage choose an uncovered site with the fewest presently available multisite guards. Every potentially useful replacement is one admissible residue at a currently unused prime. A guard that hits only one remaining site can be treated as a fresh singleton at an arbitrary prime above the span: this never steals a prime that another replacement needs. All possible multisite guards are exhausted by the finite primes through the half-span 341. At a node with k replacements left, prune only if k times the largest present number of new hits is below the number of uncovered sites. This grants all replacements the best capacity even if overlapping, so it cannot rule out a genuine cover. Thus every negative result is exact, and allows changing a dropped prime's residue or using entirely new primes.

```js
function repair(A,limit=4){
const V=[0,12,18,36,90,162,227,257,305,323,335,341],X=[...Array(342).keys()].filter(x=>!V.includes(x)&&x%3!==1&&x%5!==4&&x%7!==2),P=[];
for(let p=3;p<=341;p+=2)if(!P.some(q=>q*q<=p&&p%q===0))P.push(p);
const B=X.map((_,j)=>1n<<BigInt(j)),N=B.length,F=Array(N).fill(0n),
Aidx=new Map(A.map(([p,r],i)=>[p,i])),PM=new Map(P.map((p,i)=>[p,1n<<BigInt(i)]));
A.forEach(([p,r],i)=>X.forEach((x,j)=>{if(x%p===r)F[j]|=1n<<BigInt(i);}));
const lists=X.map(()=>[]),O=[];for(const p of P.filter(p=>p>7)){const v=new Set(V.map(x=>x%p)),M=Array(p).fill(0n);
 X.forEach((x,j)=>{if(!v.has(x%p))M[x%p]|=B[j]});
 for(let r=0;r<p;r++)if(M[r]&&(M[r]&(M[r]-1n))){
 const o={p,r,m:M[r],b:PM.get(p),old:Aidx.has(p)?1n<<BigInt(Aidx.get(p)):0n};
 O.push(o);for(let j=0;j<N;j++)if(o.m&B[j])lists[j].push(o);
 }}
function pc(m){let c=0;for(;m;m&=m-1n)c++;return c;}
let count=0, nodes=0,win=null;
function query(remove,n){
 let needed=[];for(let j=0;j<N;j++)if((F[j]&remove)===F[j])needed.push(j);
 let R=needed.reduce((m,j)=>m|B[j],0n);
 const ban=~remove;function dfs(M,k,used){
  if(!M)return [];
  if(!k)return null;
  nodes++;
  const z=pc(M);
  if(z<=k)return needed.filter(i=>M&B[i]).map(i=>[null,X[i]]);
  let lim=1;const rr=needed.filter(j=>M&B[j]),lst=[];
  for(const j of rr){
   const a=lists[j].flatMap(o=>!(o.old&ban)&&!(o.b&used)&&pc(o.m&M)>1?[o]:[]);
   for(const o of a)lim=Math.max(lim,pc(o.m&M));
   lst.push(a);}
  if(lim*k<z)return null;
  let j=0;for(let i=1;i<rr.length;i++)if(lst[i].length<lst[j].length)j=i;
  for(const o of lst[j]){const Z=dfs(M&~o.m,k-1,used|o.b);if(Z)return [[o.p,o.r],...Z];}
  const Z=dfs(M^B[rr[j]],k-1,used);if(Z)return [[null,X[rr[j]]],...Z];return null;
 }
 const Z=dfs(R,n-1,0n);if(Z)win=Z;
}
for(let n=1;n<=limit;n++){let before=count;function visit(i,k,r){if(win)return;if(!k){count++;query(r,n);if(win)win={drop:A.filter((_,i)=>r>>BigInt(i)&1n),add:win};return;}
 for(let j=i;j<=A.length-k;j++)visit(j+1,k-1,r|1n<<BigInt(j));}
 visit(0,n,0n);console.log(JSON.stringify({n,cases:count-before,nodes,win}));if(win)break;
}}

const A=[[11,10],[13,8],[17,11],[19,9],[23,15],[29,26],[31,19],[37,3],[41,1],[43,20],[47,11],[53,48],[59,33],[61,60],[67,50],[71,31],[73,53],[79,71],[83,57],[89,6],[97,19],[101,100],[103,80],[107,78],[109,13],[113,108],[127,68],[131,27],[137,111],[139,137],[149,141],[151,17],[157,155],[163,4],[179,132],[181,146],[211,110],[223,5],[229,41],[241,56],[251,75],[283,35]];
repair(A,4);
```

The known 42 plan is a modular composite guard certificate, not a prime tuple or a consecutive-prime occurrence.
