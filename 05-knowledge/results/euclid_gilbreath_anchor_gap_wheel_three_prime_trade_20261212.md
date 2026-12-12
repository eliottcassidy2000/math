# A three-prime trade in the frozen Gilbreath gap wheel

For [Fermat's 271-cutoff wheel](https://github.com/eliottcassidy2000/math/commit/6384ee6337f777335687e5667d1700c992203351), use the same half-offsets and residues. The forward wheel has 334 singly hit even gaps. Every odd prime in the wheel has at least one such private gap. In particular one cannot delete a prime while leaving the other residues fixed.

The minimum trade has **three** residue changes. Exactly one trade on at most three primes is available from the supplied witness, and the new witness has no such trade except the inverse. Thus these two wheels make a two-vertex component in the graph where one may change at most three prime residues:

| prime | old phase | new phase | private half-offset surrendered | half-offset acquired |
|---|---:|---:|---:|---:|
| 173 | 117 | 3 | 463 | 3 |
| 199 | 59 | 65 | 855 | 463 |
| 227 | 3 | 174 | 3 | 855 |

These are precisely the three gaps whose old covering primes are all in the trade. The rest retain an old covering prime. Both CRT classes still leave all 160 marked sites admissible and force every other site composite at sufficiently large starts. This is not an occurrence of the prime pattern.

Deleting 271 with up to six changes to the other residues cannot succeed from the supplied witness. This is a **local** exact check (5,342,395 recursive nodes), not a global certificate at cutoff 269. An attempted direct integer-weight dual bound at 269 did not certify infeasibility.

## Replay argument

The forced phases, through 61, have no alternatives. Project to the 85 gaps they do not cover, and record each remaining phase as a bit mask. For any assignment of substitutions, a gap is dark exactly when all old covering primes have been changed and no new phase covers it. At a dark gap any completion must change a still-unchanged prime to one of the allowed phases covering that gap. Branch on the gap with the fewest such choices.

For finding minimal nonzero trades, start from their smallest changed prime and branch on every possible new phase there, allowing only larger primes thereafter. A completion with no dark gaps may be returned immediately: skipping supersets cannot hide a minimum trade. A new phase not hitting any projected gap can be ignored because reverting that change cannot lose coverage. For a forced deletion of 271, start with that phase removed, with no new hits and no prime order restriction. The assertions replay both local searches and full positive witnesses.

```js
const w="199989972375679965996735633769516951635967594951695967534575457365996159637563156931632993732765315367398933495187512129975949873357275187572135457923934957879",o=[0];for(const x of w)o.push(o.at(-1)+Number(x));const W=o.at(-1),prime=[];
for(let x=2;x<=W;x++)if(prime.every(p=>x%p))prime.push(x);
const marks=new Set(o), U=Array.from({length:W+1},(_,i)=>i).filter(i=>!marks.has(i));
const C=prime.filter(p=>p!==2).map(p=>{const seen=new Set(o.map(x=>x%p));let opts=[];for(let a=0;a<p;a++)if(!seen.has(a))opts.push([a,U.filter(x=>x%p===a)]);return {p,opts};});
const forced=new Set(C.filter(z=>z.opts.length===1).flatMap(z=>z.opts[0][1]));
if(C.some(({p,opts})=>p<=o.length&&!opts.length))throw Error("anchor is not admissible");
const left=U.filter(x=>!forced.has(x));
const small=C.filter(z=>z.opts.length>1).map(({p,opts})=>({p,opts:opts.map(([r,t])=>[r,t.filter(x=>!forced.has(x))]).filter(x=>x[1].length)}));
const pick=new Map([[67,23],[71,18],[73,23],[79,31],[83,62],[89,60],[97,93],[101,26],[103,79],[107,26],[109,7],[113,108],[127,58],[131,55],[137,87],[139,24],[149,123],[151,24],[157,16],[163,92],[167,37],[173,117],[179,97],[181,141],[191,21],[193,121],[197,4],[199,59],[211,166],[223,30],[227,3],[229,208],[233,40],[239,107],[241,72],[251,130],[257,75],[263,49],[269,106],[271,135]]);
const kernel=(D,cap,drop=0)=>{
const {left, options, pick}=D, IX=new Map(left.map((x,j)=>[x,j])), FULL=(1n<<BigInt(left.length))-1n, p0=new Map(pick);
const G=options.map(({p,opts})=>({p,old:opts.find(z=>z[0]===p0.get(p))[1].reduce((m,x)=>m|1n<<BigInt(IX.get(x)),0n),opts:opts.filter(z=>z[0]!==p0.get(p)).map(([r,x])=>[r,x.reduce((m,y)=>m|1n<<BigInt(IX.get(y)),0n)])}));const old=left.map((_,i)=>G.reduce((v,g,j)=>v|((g.old>>BigInt(i)&1n)<<BigInt(j)),0n)),inv=left.map((_,i)=>G.flatMap((g,j)=>g.opts.filter(z=>z[1]>>BigInt(i)&1n).map(z=>[j,...z])));const bit=G.map((_,i)=>1n<<BigInt(i)),sb=left.map((_,i)=>1n<<BigInt(i));let nodes=0;const out=new Set();
let nmin=cap+1;
function dfs(ch,V,seed,chg){
  nodes++; let alive=~ch, m=0n;
  for(let u=0;u<left.length;u++)if(!(V&sb[u])&&!(old[u]&alive))m|=sb[u];
  if(!m){const s=JSON.stringify(chg.slice().sort((a,b)=>a[0]-b[0]));out.add(s);nmin=Math.min(chg.length,nmin);return;}
  if(chg.length===cap)return;
  let best;
  for(let u=0;u<left.length;u++)if(m&sb[u]){const c=inv[u].filter(z=>z[0]>seed&&(alive&bit[z[0]]));if(!c.length)return;if(!best||c.length<best.length)best=c;}
  for(const [j,r,W] of best){chg.push([G[j].p,r]);dfs(ch|bit[j],V|W,seed,chg);chg.pop();}
}
if(drop){const j=G.findIndex(g=>g.p===drop); dfs(bit[j],0n,-1,[[drop,-1]]);}
else for(let i=0;i<G.length;i++)for(const [r,W] of G[i].opts)dfs(bit[i],W,i,[[G[i].p,r]]);
return {cap,drop,nodes,nmin,n:out.size,div:[...out].slice(0,20).map(JSON.parse)};
};
const options=small.filter(z=>z.p<=271);
for(const g of C.filter(z=>z.p<=271&&z.opts.length===1))pick.set(g.p,g.opts[0][0]);
const recipe={left,pick:[...pick],options};
const T=[[173,3],[199,65],[227,174]];
const fresh=new Map(pick);for(const [p,r] of T)fresh.set(p,r);
function check(m){
 for(const [p,r] of m)if(o.some(x=>x%p===r))throw Error("marked");
 if(U.some(x=>![...m].some(([p,r])=>x%p===r)))throw Error("gap");
}
check(pick);check(fresh);
const support=[...pick].map(([p,r])=>[p,U.filter(x=>x%p===r&&[...pick].every(([q,t])=>q===p||x%q!==t)).length]);
if(support.some(a=>!a[1])||support.reduce((a,b)=>a+b[1],0)!==334)throw Error("essentiality");
const a=kernel(recipe,3),b=kernel({...recipe,pick:[...fresh]},3),d=kernel(recipe,7,271);
if(a.n!==1||JSON.stringify(a.div[0])!==JSON.stringify(T)||b.n!==1||JSON.stringify(b.div[0])!=="[[173,117],[199,59],[227,3]]"||d.n!==0||d.nodes!==5342395)throw Error("trade bounds");
console.log({a,b,d});

```
