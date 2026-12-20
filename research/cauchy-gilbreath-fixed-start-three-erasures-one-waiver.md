# Three erased reports and one waived hole: exact guard periods at six prime windows

Extend [Weil's two-erasure period calculation](https://github.com/eliottcassidy2000/math/blob/68bee1783a80312a130e31a94ecef23d98ec9688/research/weil-gilbreath-two-erasure-one-waiver-minimum-period.md) by one erasure. Of the six actual consecutive-prime windows, **exactly three** can still guarantee at most one unresolved skipped address. In each feasible case the minimum-period bank also attains the minimum cutoff; the tradeoff found at two erasures disappears at three.

| Start | Maximum erasures with one waiver, all reports available | Reports in minimum-period three-erasure bank | Its cutoff, also the minimum cutoff |
|---:|---:|---:|---:|
| 456792191 | 2 | impossible | — |
| 4771759919 | 3 | 55 | 1590586663 |
| 591027781433 | 2 | impossible | — |
| 1311466727 | 3 | 50 | 145718527 |
| 5658477233 | 3 | 39 | 1131695447 |
| 4034348767 | 2 | impossible | — |

For example at start 591,027,781,433 the skipped addresses +44 and +86 have only three distinct odd prime divisors in union: 7, 84,432,540,211 and 84,432,540,217. Erasing those three defeats any candidate bank. The fixtures are fixed actual windows, not a prime frequency or general gap bound.

## Exact optimizer: shared unions and private credits

A selected report bank permits at most one unresolved hole after e erasures iff the report-set union for every **pair of distinct holes** has size ≥e+1. With the full divisor bank this also gives the cutoff: for each hole pair read the (e+1)-st smallest divisor in its union, and take the maximum. If any pair has fewer, e erasures are impossible regardless of cutoff.

For minimum product, fix a subset S of shared reporters. At each hole i, only the **number k_i of private reporters** matters; always choose the cheapest k_i from its private list. The exact constraints reduce to
     
    k_i + k_j ≥ e+1 − |S ∩ (F_i ∪ F_j)|.
     
This holds even when some hole is initially unreported. Since distinct private reporter sets are disjoint, each k_i is a separate integer credit. For a violated pair, any feasible completion must increase at least one of its two credits, so branch on precisely those two ways. Start with all immediate lower bounds from the other hole's maximum credit. Maintain exact products and memoize the credit vector. Nothing is gained by buying more than e+1 private reports at one hole. The same proof works for b waivers by replacing pairs with (b+1)-sets and branching on a violated group; this refines local factor rules without assuming independent misses. The replay below is for e=3 and b=1, with the fixed parity reporter protected as in Weil's setup.

## Standalone replay

```js
function opt(Q,T=Infinity){
 const L=Q.map(P=>P.filter(p=>p<=T)), H=L.length, U=[...new Set(L.flat())].sort((a,b)=>a-b), S=U.filter(p=>L.filter(P=>P.includes(p)).length>1);
 const pc=(x)=>{let c=0;for(;x;x&=x-1)c++;return c;};
 const M=L.map(P=>P.reduce((z,p)=>{const j=S.indexOf(p);return j<0?z:z|1<<j;},0));
 const N=L.map(P=>P.filter(p=>!S.includes(p)).slice(0,4)), cap=N.map(P=>P.length);
 const E=[];for(let i=0;i<H;i++)for(let j=i+1;j<H;j++)E.push([i,j,M[i]|M[j]]);
 let best=null,visits=0,feasible=0;
 for(let s=0;s<1<<S.length;s++){
  const nb=Array(H).fill(0);let ok=true;
  for(const [i,j,v]of E){
   const d=4-pc(s&v);if(cap[i]+cap[j]<d){ok=false;break;}
   nb[i]=Math.max(nb[i],d-cap[j]);nb[j]=Math.max(nb[j],d-cap[i]);
  }
  if(!ok)continue;feasible++;
  const R=S.filter((_,j)=>s>>j&1),B=E.flatMap(([i,j,v])=>{const d=4-pc(s&v);return d>0?[[i,j,d]]:[]});
  let p=R.reduce((r,x)=>r*BigInt(x),2n);
  for(let j=0;j<H;j++)for(const x of N[j].slice(0,nb[j]))p*=BigInt(x);
  const seen=new Set;
  function go(p){
   if(best&&p>=best.value)return;
   const key=nb.join("");if(seen.has(key))return;seen.add(key);visits++;
   let gap=0,a,b;
   for(const [i,j,d]of B)if(d-nb[i]-nb[j]>gap){gap=d-nb[i]-nb[j];a=i;b=j;}
   if(!gap){const bank=R.concat(...N.map((P,i)=>P.slice(0,nb[i]))).sort((a,b)=>a-b);
    if(E.some(([i,j])=>new Set([...L[i],...L[j]].filter(x=>bank.includes(x))).size<4))throw Error("witness");
    best={bank,value:p};return;}
   const choices=[a,b].filter(i=>nb[i]<cap[i]).sort((i,j)=>N[i][nb[i]]-N[j][nb[j]]);
   for(const i of choices){const x=N[i][nb[i]];nb[i]++;go(p*BigInt(x));nb[i]--;}
  }
  go(p);
 }
 return [best&&{...best,value:String(best.value)},visits,feasible];
}
function cutoff(Q){
 let c=0;for(let i=0;i<Q.length;i++)for(let j=i+1;j<Q.length;j++){
  const b=[...new Set([...Q[i],...Q[j]])].sort((a,b)=>a-b);if(b.length<4)return null;
  c=Math.max(c,b[3]);
 }return c;
}
const A=[[456792191,"45154515673"],[4771759919,"64272427246"],
 [591027781433,"765154515673"],[1311466727,"373215181518"],
 [5658477233,"345154515"],[4034348767,"515451545"]];
const expected=[[2,null,null],[3,55,1590586663],[2,null,null],
                [3,50,145718527],[3,39,1131695447],[2,null,null]];
for(let z=0;z<A.length;z++){
 const [n,w]=A[z],Z=[0];for(const x of w)Z.push(Z.at(-1)+2*Number(x));
 const H=Array.from({length:Z.at(-1)/2-1},(_,i)=>2*i+2).filter(x=>!Z.includes(x));
 const factor=v=>{const L=[];for(let d=3;d*d<=v;d+=2)
  if(v%d===0){L.push(d);do v/=d;while(v%d===0);}if(v>1)L.push(v);return L;};
 if(Z.some(h=>String(factor(n+h))!==String(n+h)))throw Error("marked");
 const Q=H.map(h=>factor(n+h));if(Q.some((L,i)=>L.includes(n+H[i])))throw Error("skipped");
 let e=Infinity;for(let i=0;i<H.length;i++)for(let j=i+1;j<H.length;j++)
  e=Math.min(e,new Set(Q[i].concat(Q[j])).size-1);
 const c=cutoff(Q),[a]=c?opt(Q):[null],[b]=c?opt(Q,c):[null];
 if(String([e,a?.bank.length??null,c])!==String(expected[z])||
    a?.value!==b?.value||(c&&a.bank.at(-1)!==c))throw Error("frontier");
 console.log({n,e,c,a});
}
// Check branch-and-bound against every report subset on small synthetic boards.
let seed=81;const rand=()=>((seed=(Math.imul(1664525,seed)+1013904223)>>>0)>>>16);
for(let t=0;t<50;t++){
 const P=[3,5,7,11,13,17,19],Q=Array.from({length:5},()=>P.filter(()=>rand()%2));
 let b=null;
 for(let s=0;s<128;s++){
  const bank=P.filter((_,j)=>s>>j&1),R=Q.map(L=>L.filter(x=>bank.includes(x)));
  if(R.some((L,i)=>R.slice(i+1).some(M=>new Set(L.concat(M)).size<4)))continue;
  const p=bank.reduce((a,x)=>a*BigInt(x),2n);if(b==null||p<b)b=p;
 }
 const [a]=opt(Q);
 if((a?.value??null)!==(b==null?null:String(b)))throw Error("toy");
}
```

## Older archive inputs

- [Marked divisor board](https://github.com/eliottcassidy2000/math/commit/8ad10f95841b58abda932a87aa34986edad086b2): carry the actual prime assignments through the CRT packing, not a pooled degree.
- [Bellman endpoint surplus](https://github.com/eliottcassidy2000/math/blob/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42/research/collatz-first-hit-endpoint-budget-local-law.md): separate the named endpoint costs from the shared transport choice.
- [Four-link forbidden masks](https://github.com/eliottcassidy2000/math/blob/863acee09cf1593f2421680a57d2dd04f925bca9/research/erdos600-four-link-forbidden-mask-census-and-sparse-rule.md): check each small support for failure. Here the support is the union of reporters at two named skipped sites.
