# An improving Hoffman–Singleton observation bank needs ten survivors on each shore

This is an independent partial screen for a hypothetical 23-read bank; the complete [24-read optimum](https://github.com/eliottcassidy2000/math/blob/62251a5dee350f563cc9ea2818bce1aaa83332f1/research/ramanujan_hoffman_singleton_exact_twenty_four_observed_reads.md) was subsequently reported with its own replay. In this screen, any 27-site induced guard avoiding every induced cycle of length divisible by three must keep at least **10 sites on each shore**. In particular the 20+7, 19+8 and 18+9 splits do not work. This strengthens the [two-opposite-site screen through four deletions](https://github.com/eliottcassidy2000/math/blob/76f1df1e7028ac638aa64b37db37501d1f024cc1/research/hoffman-singleton-opposite-shore-pair-screen.md), not the global lower bound. Use the [weighted-transversal reduction](https://github.com/eliottcassidy2000/abstract-structures/blob/b385d82fbc25cd1611882584ccdb0fd57760d195/abstract-concepts/observed-guard-repair-weighted-transversal-moore-seven.md) and the [18-read lower bound](https://github.com/eliottcassidy2000/math/blob/598cde84532241dd724febddefc9a334d3085b4c/research/hoffman-singleton-33-site-integral-spectral-defect.md).

Use coordinates P_(a,b), Q_(c,d) over F5, with attachments d=b+ac, row edges ±1 for P and ±2 for Q. Swapping the shores preserves the graph: P_(a,b) maps to Q_(a,2b), Q_(c,d) to P_(−2c,2d).

**First screen: exactly two Q vertices.** For each row retain the lengths from 0 to 3 of induced P paths between their attachment points. Length zero is allowed for shared surviving points; a four-edge arc is excluded by the closing pentagon chord. If the Q vertices are adjacent, an induced cycle containing both must use their edge, and the only forbidden total is 6, using a length-three P path. If they are nonadjacent, their induced cycle with only those two Q sites uses two paths on distinct P rows: every Q site has just one neighbor in each row. Thus the total length is four plus the sum of two retained lengths. The disallowed length pairs are precisely (0,2), (1,1), (2,3), allowing reversal. These are exact conditions for this restricted screen; longer cycles can use more Q sites.

**Second screen: all selected vertices.** If k P sites are removed, a 27-site bank needs k+2 Q sites. Enumerate the cliques of that size in the compatible-pair graph for each deletion pattern, then test every resulting induced graph. Start a path at its least vertex and extend without revisiting vertices or admitting a chord. Whenever a new vertex joins the root, either record the resulting forbidden length or stop extending; the edge to the root would be a chord in a longer cycle. This detects all forbidden lengths. The census below records the *first DFS witness*, not the shortest forbidden cycle or the number of such cycles in each bank.

| P holes | P patterns passing pair screen | Q banks passing pair screen | First witnesses: 6, 9, 12, 18 |
|---:|---:|---:|---|
| 5 | 50 | 6250 | 0, 27, 4940, 1283 |
| 6 | 1250 | 57000 | 193, 503, 45128, 11176 |
| 7 | 20000 | 283000 | 9404, 29140, 206909, 37547 |

A first-stage survivor list is not a certificate. Most failures here are at length 12 or 18, making the earlier short-cycle counterexample systematic. In the Gilbreath context the analogous distinction is between screening local receipts and preserving the full marked dependency; no actual-prime statement follows from this graph test.

## Replay

```js
const m5=x=>(x%5+5)%5,A=Array.from({length:50},()=>[]);
function edge(a,b){A[a].push(b);A[b].push(a)}
for(let a=0;a<5;a++)for(let b=0;b<5;b++){
 edge(5*a+b,5*a+(b+1)%5);edge(25+5*a+b,25+5*a+(b+2)%5);
 for(let c=0;c<5;c++)edge(5*a+b,25+5*c+(b+a*c)%5);
}
const table=[];
for(let i=0;i<25;i++)for(let j=i+1;j<25;j++){
 const c=i/5|0,d=i%5,f=j/5|0,g=j%5,adj=c===f&&[2,3].includes(m5(d-g));
 const R=Array.from({length:5},(_,a)=>Array.from({length:32},(_,m)=>{
  const b=m5(d-a*c),e=m5(g-a*f);
  if(m&(1<<b|1<<e))return 0;
  if(b===e)return 1;
  let q=0;
  for(const s of [-1,1]){
   let h=m5(b+s),k=1;
   while(h!==e&&!(m>>h&1)){h=m5(h+s);k++}
   if(h===e&&k!==4)q|=1<<k;
  }
  return q;
 }));
 table.push([i,j,adj,R]);
}
const conflict=Array.from({length:16},(_,a)=>((a&1?4:0)|(a&2?2:0)|(a&4?9:0)|(a&8?4:0)));
function failure(S){
 const M=new Set(S);
 for(const x of S){
  function go(p){
   for(const y of A[p.at(-1)])if(M.has(y)&&y>x&&!p.includes(y)&&
        !p.slice(1,-1).some(v=>A[y].includes(v))){
    if(p.length>=3&&A[y].includes(x)){
     if((p.length+1)%3===0)return p.length+1;
     continue;
    }
    const r=go([...p,y]);if(r)return r;
   }
  }
  const r=go([x]);if(r)return r;
 }
 return 0;
}
function scan(k){
 const G=Array(25).fill(0), goal=k+2;
 let Psets=0, cliques=0, totals={};
 function visit(rem,pos,mask){
  if(rem){for(let j=pos;j<=25-rem;j++)visit(rem-1,j+1,mask|1<<j);return}
  const a=mask&31,b=mask>>5&31,c=mask>>10&31,d=mask>>15&31,e=mask>>20;G.fill(0);
  for(const [i,j,adj,R] of table){
   const x=R[0][a],y=R[1][b],z=R[2][c],w=R[3][d],v=R[4][e];
   if(adj?((x|y|z|w|v)&8):((conflict[x]&y)||(conflict[x|y]&z)||
     (conflict[x|y|z]&w)||(conflict[x|y|z|w]&v)))continue;
   G[i]|=1<<j;G[j]|=1<<i;
  }
  let exists=false,P=Array.from({length:25},(_,j)=>j).filter(j=>!(mask&(1<<j)));
  function dfs(p,B){
   if(p.length===goal){
    exists=true;cliques++;
    const r=failure([...P,...p]);totals[r]=(totals[r]||0)+1;return;
   }
   while(B){const v=B&-B;B^=v;const i=31-Math.clz32(v);dfs([...p,25+i],B&G[i]);}
  }
  dfs([],(1<<25)-1);Psets+=exists;
 }
 visit(k,0,0);return {k,Psets,cliques,totals};
}
const expected=[
 {k:5,Psets:50,cliques:6250,totals:{9:27,12:4940,18:1283}},
 {k:6,Psets:1250,cliques:57000,totals:{6:193,9:503,12:45128,18:11176}},
 {k:7,Psets:20000,cliques:283000,totals:{6:9404,9:29140,12:206909,18:37547}}
];
for(const e of expected){
 const got=scan(e.k);
 if(JSON.stringify(got)!==JSON.stringify(e))throw Error(JSON.stringify(got));
 console.log(got);
}
```
