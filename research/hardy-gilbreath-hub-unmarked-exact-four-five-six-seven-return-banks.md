# Six hub returns fail a unique pair of permissive primes; seven require three

This extends the [global depth-1–3 census](https://github.com/eliottcassidy2000/math/blob/13e0fe85a352c9b949aa7d82cd4e281a6651bc6b/research/gilbreath-hub-global-joint-prime-banks-depth123.md) for the fixed cap-291 hub to depths four through seven. At each depth the bank consists only of primes that individually allow that many returns. The simultaneous choice is one physical tuple of words; the starting phase for each prime can then be chosen separately.

| Complete returns | Relevant individually permissive primes | Word tuples surviving the entire bank |
| ---: | ---: | ---: |
| 4 | 95 | **83,506** |
| 5 | 115 | **164,224** |
| 6 | 137 | **0** |
| 7 | 158 | **0** |

At six returns **{199,223}** is the only inconsistent pair, out of 9,316 tested pairs. At seven returns every pair works (12,403 checks), but **{199,241,263}** is inconsistent. Thus the minimum obstruction size really changes from two to three as the permissible bank changes. These are results for one hub and an unmarked phase model, not prime realizations or a bound at the leading Gilbreath boundary.

## The surviving objects are unions of boxes

By the [five-block decomposition](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md), each return word is an address in a product of five sets of sizes 3,3,2,2,3. All paths in a block have the same end and the same physical advance. Fix a prime p and a starting residue r. A block choice survives just when its own marked offsets all miss zero. Hence the allowed addresses at that phase are a Cartesian box. At depth m, shift r by 60,060 between returns; their concatenation is still one box, now in 5m coordinates. The individual prime condition is the union of these boxes over its legal phases.

Intersect banks by intersecting choice masks coordinate by coordinate. Delete contained boxes after each intersection; then count without double counting by recursively conditioning on a choice in the first coordinate and merging identical suffix boxes. This avoids enumerating 108^m tuples. The replay regenerates the words and checks the product factorization for every nonempty phase. Once p>180m+1, no physical tuple can cover all p residues, so such a prime imposes no restriction; all pair minimality claims are global within the definition.

At depth four the final 83,506 addresses are covered by 145 boxes in the replay order; at depth five the 164,224 addresses are covered by 33. These are cover sizes after containment pruning, not necessarily minimum box covers. At depth six, 199 allows two maximal boxes and 223 one. Their separate intersections fail in block 14 or block 16 respectively (one-based over the six returns). That exposes exactly where the physical choices clash, even though each prime by itself admits full returns. At depth seven the disjoint triple is certified by the same intersection operation; a higher-order obstruction here does not come from fixing separate physical start phases ahead of time.

## Standalone JavaScript replay

```js
function shortest(a,b,H,x0,ps){
 const d=Math.floor((H-b-x0)/a)+1,W=ps.reduce((n,p)=>n*p),N=d*W,ok=new Uint8Array(W);
 const m=(z)=>(z%W+W)%W;for(let r=0;r<W;r++)ok[r]=ps.every(p=>r%p);
 // Solve one parity chart; reversed, negated visits give the twin chart.
 const A=Array.from({length:N},()=>[]),B=Array.from({length:N},()=>[]);
 for(let j=0;j<d;j++)for(let r=0;r<W;r++){
  const x=x0+a*j,e=j%2;if(!ok[m(r-2*x)]||!ok[m(r+2*b*e)]||!ok[m(r+2*x+2*b)])continue;
  for(const k of [j-1,j+1])if(k>=0&&k<d){
   const y=x0+a*k,z=m(r+2*(x+y)+2*b),ee=k%2;
   if(!ok[m(z-2*y)]||!ok[m(z+2*b*ee)]||!ok[m(z+2*y+2*b)])continue;
   const s=j*W+r,t=k*W+z;A[s].push(t);B[t].push(s);
  }
 }
 const order=[],seen=new Uint8Array(N);
 function forest(s){seen[s]=1;for(const u of A[s])if(!seen[u])forest(u);order.push(s);}
 for(let s=0;s<N;s++)if(!seen[s])forest(s);
 const label=new Int32Array(N).fill(-1),comps=[];
 for(let i=order.length-1;i>=0;i--){const s=order[i];if(label[s]>=0)continue;const stack=[s];label[s]=comps.length;for(const u of stack)for(const v of B[u])if(label[v]<0){label[v]=comps.length;stack.push(v);}comps.push(stack);}
 let best=1e9,cert=null,starts=0;const stamp=new Uint32Array(N),dist=new Uint16Array(N),pre=new Int32Array(N),Q=new Int32Array(N);
 for(const C of comps)if(C.length>1)for(const s of C){starts++;
  let qh=0,qt=0;Q[qt++]=s;stamp[s]=starts;dist[s]=0;
  while(qh<qt){const u=Q[qh++],D=dist[u]+1;if(D>=best)break;
   for(const v of A[u])if(label[u]===label[v]){
    if(v===s){best=D;cert=[];let x=u;while(x!==s){cert.push(x);x=pre[x];}cert.push(s);cert.reverse();break;}
    if(stamp[v]!==starts){stamp[v]=starts;dist[v]=D;pre[v]=u;Q[qt++]=v;}
   }
  }
 }
 const j=cert?.map(n=>Math.floor(n/W)),x=j?.map(j=>x0+a*j);
 const gaps=x?.flatMap((y,i)=>j[i]%2?[y+b,y]:[y,y+b]);
 return {d,W,starts,comps:comps.filter(c=>c.length>1).map(x=>x.length),best:cert?best:null,startsAt:cert?.[0],gaps,A,all:comps,advance:gaps?.reduce((s,h)=>s+2*h,0)};
}
const {A,all:components,W}=shortest(15,162,291,9,[7,11,13]);
const C=new Set(components.find(c=>c.length>1)),r=5092,x=u=>9+15*Math.floor(u/W),e=u=>Math.floor(u/W)%2;
const words=[];function go(u,S){for(const t of A[u])if(C.has(t)){if(t===r)words.push(S.slice());else go(t,[...S,t]);}}go(r,[r]);
const marks=words[0].filter(t=>words.every(w=>w.includes(t)));
const blocks=[];
for(let i=0;i<marks.length;i++){
 const choices=new Set;let base=0;
 for(const w of words){
  const l=w.indexOf(marks[i]),h=i+1<marks.length?w.indexOf(marks[i+1]):w.length;
  base=w.slice(0,l).reduce((n,u)=>n+4*x(u)+324,0);choices.add(w.slice(l,h).join(","));
 }
 blocks.push([...choices].map(q=>{let P=base;const O=[P];for(const n of q.split(",").map(Number)){
   O.push(P+2*(x(n)+162*e(n)));P+=4*x(n)+324;O.push(P);
 }return O;}));
}
if(words.length!==108||marks.length!==69||blocks.filter(B=>B.length>1).map(B=>B.length).join()!=="3,3,2,2,3")throw Error("factor");
let O=[[]];for(const B of blocks)O=O.flatMap(A=>B.map(Q=>[...A,...Q]));O=O.map(w=>[...new Set(w)]);
const mod=60060,NWORD=108;
const ps=[];for(let p=2;p<=1081;p++)if(ps.every(q=>p%q))ps.push(p);
function bank(m){
 const all=[];
 for(const p of ps.filter(p=>p>=17&&p<=180*m+1)){
  const R=Array.from({length:p},()=>[]);for(let w=0;w<NWORD;w++){const bad=new Uint8Array(p);for(const o of O[w])bad[(p-o%p)%p]=1;for(let r=0;r<p;r++)if(!bad[r])R[r].push(w);}
  const H=R.map((_,r)=>Array.from({length:m},(_,j)=>R[(r+mod*j)%p])).filter(X=>X.every(q=>q.length));
  const upper=H.reduce((s,B)=>s+B.reduce((s,C)=>s*C.length,1),0);
  if(upper)all.push({p,H,upper});
 }
 return all.sort((a,b)=>a.upper-b.upper||a.p-b.p);
}

const Ds=[3,3,2,2,3],dg=Array.from({length:108},(_,i)=>Ds.map((d,j)=>Math.floor(i/Ds.slice(j+1).reduce((a,b)=>a*b,1))%d));
const pc=[0,1,1,2,1,2,2,3];
function fac1(A){const m=[0,0,0,0,0];for(const i of A)for(let j=0;j<5;j++)m[j]|=1<<dg[i][j];if(m.reduce((s,x)=>s*pc[x],1)!==A.length)throw Error("nonfactor");return m;}
function pack(a){return a.map(x=>String.fromCharCode(x)).join("");}
const unique=A=>[...new Set(A)];
function prune(A){
 const B=unique(A).map(x=>[x,[...x].reduce((z,y)=>z*pc[y.charCodeAt(0)],1)]).sort((a,b)=>b[1]-a[1]);
 const C=[];for(const [x,n] of B){if(!C.some(([y,m])=>m>n&&[...x].every((a,j)=>(a.charCodeAt(0)&y.charCodeAt(j))===a.charCodeAt(0))))C.push([x,n]);}
 return C.map(x=>x[0]);
}
function intersect(A,B){const out=[];for(const a of A)for(const b of B){let z="";for(let j=0;j<a.length;j++){const x=a.charCodeAt(j)&b.charCodeAt(j);if(!x)break;z+=String.fromCharCode(x);}if(z.length===a.length)out.push(z);}return prune(out);}
function charbox(q){return prune(q.H.map(B=>pack(B.flatMap(fac1))));}
function count(boxes){
 const memo=new Map();
 function dfs(B){if(!B.length)return 0n;if(!B[0].length)return 1n;const k=B.join(",");if(memo.has(k))return memo.get(k);let n=0n;
 for(const bit of [1,2,4])n+=dfs(unique(B.filter(x=>x.charCodeAt(0)&bit).map(x=>x.slice(1))));
 memo.set(k,n);return n;}
 return dfs(boxes);
}
function bd(m){
 const A=bank(m);let Z=[pack(Array.from({length:m},()=>Ds.map(x=>(1<<x)-1)).flat())];
 const rows=[];for(const x of A){const c=charbox(x);Z=intersect(Z,c);const n=count(Z);if(!rows.length||n!==rows.at(-1)[1])rows.push([x.p,n,Z.length]);if(!n)break;}
 return {rows,Z,A};
}

function meets(A,B){for(const a of A)for(const b of B){let j=0;for(;j<a.length;j++)if(!(a.charCodeAt(j)&b.charCodeAt(j)))break;if(j===a.length)return true;}return false;}
const expected=[[4,95,83506n],[5,115,164224n],[6,137,0n],[7,158,0n]];
for(const [m,k,v] of expected){
 const {rows,A:bankM}=bd(m);
 if(bankM.length!==k||rows.at(-1)[1]!==v)throw Error("frontier "+m);
 if(m<6){console.log(m,rows.map(([p,n,b])=>[p,String(n),b]));continue;}
 const C=bankM.map(x=>[x.p,charbox(x)]),bad=[];
 for(let i=0;i<C.length;i++)for(let j=i+1;j<C.length;j++)if(!meets(C[i][1],C[j][1]))bad.push([C[i][0],C[j][0]].sort((a,b)=>a-b));
 if(JSON.stringify(bad)!==(m===6?"[[199,223]]":"[]"))throw Error("pairs");
 const box=p=>C.find(([q])=>q===p)[1];
 if(m===6){
  const cl=[];for(const a of box(199))for(const b of box(223)){
   const x=[...a].map((v,j)=>(v.charCodeAt(0)&b.charCodeAt(j))?0:j+1).filter(Boolean);
   cl.push(x.join(","));
  }
  if(cl.sort().join(";")!=="14;16")throw Error("block obstructions");
 }else if(intersect(intersect(box(199),box(241)),box(263)).length)throw Error("triple");
 console.log(m,bad,rows.map(([p,n,b])=>[p,String(n),b]));
}
```
