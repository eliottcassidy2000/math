# Two simultaneous cubic trades cannot break the seven-name barrier

[Gauss's sequential trade closure](gauss-ten-slab-elementary-cubic-trade-components.md) checks paths whose intermediate signs stay Boolean. Here neither individual move is required to be legal. For every six-name seed on the 5-of-10 slice, adding two signed elementary cubic trades, each illegal on its own, can return to Boolean signs but never gives eight essential names. Across the four labeled orbit representatives, this yields 30, 58, 18, and 50 distinct outputs, six of support size six in each case; all others have support size seven.

Write the update as f+2t+2u, where each signed trade takes values 0 or ±1. On singly covered sites the trade must be opposite to the seed f. On doubly covered sites the two trades must be opposite to *each other*: if equal they sum to ±2, producing ±3 or ±5 after updating. Thus the bad sites of each trade must be covered by the other, and the two signed supports cannot agree anywhere they overlap. These conditions are also sufficient. On acceptance the sign mask changes by the symmetric difference of the two supports. If either individual move was already legal, any Boolean outcome of the sum is covered by the earlier sequential argument, since the second move is then legal after the first.

The standalone replay uses the same 2-factor/pentagon seed formula as [the prism analysis](https://github.com/eliottcassidy2000/abstract-structures/blob/487406b29b6927667d8b9467f77d24b1ccd541e6/concepts/curvature-and-duality/seven-name-cubic-prism-tower-and-double-exchange-obstruction.md). It uses one bad site of the first trade to shortlist the only possible second trades. Relabeling the six names preserves the full ten-name move system, so four orbit representatives suffice. This closes simultaneous two-trade jumps from six-name seeds, not three-trade jumps or higher-support components.

```js
const pc=x=>{let n=0;while(x){x&=x-1;n++}return n};
const X=Array.from({length:1024},(_,x)=>x).filter(x=>pc(x)===5);
const sw=(x,a,b)=>(((x>>a)^(x>>b))&1)?x^((1<<a)|(1<<b)):x;
function read(x,G,H){
 x&=63;const k=pc(x);
 if(k>3)return -read(x^63,G,H);
 if(!k)return -5;
 if(k===1)return -1;
 if(k===2)return G.has(x)?-1:1;
 return x&1?(H.has(x^1)?1:-1):(H.has((x^63)^1)?-1:1);
}
const G0=new Set([3,6,12,24,33,48]), H0=new Set([6,12,24,34,48]),
 J0=new Set([6,20,24,34,40]);
const Q=x=>read(sw(x,1,6),G0,H0)+read(x,G0,J0)-read(x,G0,H0);
const rho=x=>sw(sw(sw(x,0,6),2,5),3,4);
if(!X.every(x=>Q(x)===Q(rho(x))))throw Error('reflection');
const eq=[];
for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)
 if(X.every(x=>Q(x)===Q(sw(x,i,j))))eq.push([i,j]);
if(JSON.stringify(eq)!=='[[7,8],[7,9],[8,9]]')throw Error('support');
const E=[];
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)E.push([i,j]);
const graphs=[];
function pick(i,g,d){
 if(g.length===6){graphs.push(new Set(g));return}
 for(let t=i;t<E.length;t++){
  const [a,b]=E[t];if(d[a]<2&&d[b]<2){
   d[a]++;d[b]++;pick(t+1,[...g,(1<<a)|(1<<b)],d);d[a]--;d[b]--;
  }
 }
}
pick(0,[],Array(6).fill(0));
let pent=[];
function pentGo(p,r){
 if(!r.length){
  if(p[1]<p[4])pent.push(new Set(p.map((x,i)=>(1<<x)|(1<<p[(i+1)%5]))));
  return;
 }
 for(const t of r)pentGo([...p,t],r.filter(x=>x!==t));
}
pentGo([1],[2,3,4,5]);

const shifts=X.map((_,i)=>1n<<BigInt(i)), idx=new Map(X.map((x,i)=>[x,i]));
const moves=[];
function pairs(v,l){
 if(v.length){const [i,...r]=v;for(const j of r)pairs(r.filter(a=>a!==j),[...l,[i,j]]);return;}
 let p=0n,n=0n; X.forEach((x,i)=>{let u=1;for(const [a,b] of l)u*= (x>>a&1)-(x>>b&1);if(u===1)p|=shifts[i];if(u===-1)n|=shifts[i]});
 moves.push([p,n,p|n,l]);moves.push([n,p,p|n,l.map(([a,b],i)=>i?[a,b]:[b,a])]);
}
function choose(i,v){if(v.length===6){pairs(v,[]);return;}for(;i<=4+v.length;i++)choose(i+1,[...v,i]);}
choose(0,[]);
const swaps=[];for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)swaps.push([i,j,X.map(x=>idx.get(sw(x,i,j)))]);
function ess(v){let a=Array.from({length:10},(_,i)=>i);for(const [i,j,P] of swaps)if(a[i]!==a[j]&&P.every((x,y)=>!!(v&shifts[x])===!!(v&shifts[y]))){const c=a[j];a=a.map(z=>z===c?a[i]:z)}return 10-Math.max(...a.map(z=>a.filter(w=>w===z).length));}
const pack=f=>X.reduce((s,x,i)=>f(x)>0?s|shifts[i]:s,0n);

const seeds=[];
const perms=[];
function perm(t){if(t.length===6){perms.push(t);return}for(let i=0;i<6;i++)if(!t.includes(i))perm([...t,i]);}
perm([]);
const canon=new Set();
for(const G of graphs)for(const H of pent){
 const v=Array.from({length:64},(_,x)=>read(x,G,H));if(canon.has(v.join()))continue;
 for(const p of perms){const w=v.map((_,x)=>v[p.reduce((s,i,j)=>s|((x>>j&1)<<i),0)]);canon.add(w.join())};
 seeds.push([G,H]);
}
const hits=[];
for(const [G,H] of seeds){
 const v=pack(x=>read(x,G,H));
 const B=moves.map(([p,n,d,l])=>[(p&v)|(n&~v),p,n,d,l]).filter(x=>x[0]);
 const S=X.map(()=>[]);
 for(let i=0;i<B.length;i++)for(let k=0;k<shifts.length;k++)if(B[i][3]&shifts[k])S[k].push(i);
 const sets=new Map();let checked=0;
 for(let i=0;i<B.length;i++){const [a,p,n,d,l]=B[i];const j0=shifts.findIndex(s=>a&s);
 for(const j of S[j0]){if(j<=i)continue;const [b,P,N,D,L]=B[j];if((a&~D)||(b&~d)||(p&P)||(n&N))continue;const out=v^d^D;if(!sets.has(out))sets.set(out,ess(out));checked++;
 if(sets.get(out)>=8)throw Error("eight-name witness");
 }}
 hits.push({G:[...G],H:[...H],checked,states:sets.size,profile:[...sets.values()].reduce((a,k)=>(a[k]=(a[k]??0)+1,a),{})})
}
if(canon.size!==840||moves.length!==6300||JSON.stringify(hits.map(x=>[x.checked,x.states]))!=="[[3436,30],[3436,58],[3328,18],[3424,50]]")throw Error("census");
```
