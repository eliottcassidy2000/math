# Exact ternary-safe budgets on 20-, 24- and 28-site matching covers

We classified the five-, six- and seven-sheet covers of K4 with no triangles or squares, with the four branch names retained. A vertex set is **safe** if it contains no induced cycle whose length is divisible by three. The results classify the minimal number of vertices to delete before the residual set is safe, not just before it is hexagon-free.

| sheets | named matching charts up to common sheet relabeling | minimum deletions : number of charts |
|---:|---:|---|
| 5 | 5 | 4 : 5 |
| 6 | 203 | 4 : 25, 5 : 158, 6 : 20 |
| 7 | 7,492 | 4 : 42, 5 : 6,203, 6 : 1,247 |

Thus a 20-site component always supplies 16 safe sites; a 24-site component supplies 18, 19 or 20, and a 28-site component supplies 22, 23 or 24. In the [conditional Moore-57 four-branch construction](https://github.com/eliottcassidy2000/math/blob/5b43d156260caeea133c3ee7a4d8cb44f0417726/research/moore57-four-branch-3039-observer.md), a chart containing a five-sheet component improves the fixed bank to **3,037 reads**: keep those 16, at least ceil(7·204/10)=143 remaining leaves, and the 54-site star. A six-sheet component always gives at most **3,038**, and a seven-sheet component gives at most **3,036** (22 + ceil(196·7/10) + 54 survivors). No existence of these small components is assumed; when none occurs the general 3,039 theorem still applies.

## Exhaustive reduction

Normalize the transports from branch 0 to identity. Call the maps along 1→2→3→1 p,q,r. After normalization, a sheet relabeling acts by simultaneous conjugation. The only cyclic nonbacktracking closed walks of length 3 or 4 in K4 are simple triangles and squares. Thus excluding 3- and 4-cycles means precisely that p,q,r, qp,rq,pr,rqp have no fixed points. Pick one p per derangement cycle type. For the remaining q,r choices, deduplicate by the centralizer of p, yielding the numbers above. One- through three-sheet components are impossible by the [small-cover argument](https://github.com/eliottcassidy2000/math/blob/a933697934c156388221c45d420cde59b3a2e311/research/moore57-four-branch-girth-six-3042-observer.md), so on five through seven sheets these graphs are connected.

For each chart enumerate induced cycles by growing an induced path starting at the smallest label; a vertex adjacent to the start closes the path and is not extended. Store masks of the bad cycles. At each hitting-set branch choose an unhit mask: its vertices are the complete list of possibilities for the next deletion. This is exhaustive for all forbidden lengths.

## Replay (JavaScript)

```js
const expected={5:[5,{"4":5}],6:[203,{"4":25,"5":158,"6":20}],7:[7492,{"4":42,"5":6203,"6":1247}]};
for(const k of [5,6,7]){
 const n=4*k, P=[];
 function perm(s){if(s.length===k){P.push(s);return;}for(let i=0;i<k;i++)if(!s.includes(i))perm([...s,i]);}
 perm([]);
 const D=P.filter(p=>p.every((x,i)=>x!==i));
 function type(p){
  const S=new Set(),a=[];
  for(let i=0;i<k;i++)if(!S.has(i)){
   let j=i,h=0;do{S.add(j);h++;j=p[j];}while(j!==i);a.push(h);
  }
  return a.sort().join("");
 }
 function conjugate(t,u){
  return t.map(p=>{const h=[];for(let i=0;i<k;i++)h[u[i]]=u[p[i]];return h.join("");}).join("");
 }
 const reps=[];
 for(const p of Object.values(Object.fromEntries(D.map(p=>[type(p),p])))){
  const U=P.filter(u=>p.every((x,i)=>u[x]===p[u[i]])), S=new Set();
  for(const q of D)if(p.every((x,i)=>q[x]!==i))
   for(const r of D)if(q.every((x,i)=>r[x]!==i)&&r.every((x,i)=>p[x]!==i)&&p.every((x,i)=>r[q[x]]!==i)){
    const t=[p,q,r];if(S.has(t.flat().join("")))continue;
    for(const u of U)S.add(conjugate(t,u)); reps.push(t);
   }
 }
 const counts={};
 for(const t of reps){
  const A=Array.from({length:n},()=>new Set()), add=(u,v)=>{A[u].add(v);A[v].add(u);};
  for(let i=0;i<k;i++){
   for(let j=1;j<4;j++)add(i,j*k+i);
   for(let j=0;j<3;j++)add((j+1)*k+i,(1+(j+1)%3)*k+t[j][i]);
  }
  const masks=new Set();
  for(let s=0;s<n;s++)for(const v of A[s])if(v>s){
   (function walk(p,m){
    for(const u of A[p.at(-1)])if(u>s&&!(m>>u&1)&&!p.slice(1,-1).some(v=>A[u].has(v))){
     if(A[s].has(u)){if((p.length+1)%3===0)masks.add(m|1<<u);}
     else walk([...p,u],m|1<<u);
    }
   })([s,v],(1<<s)|(1<<v));
  }
  const pc=x=>x.toString(2).replaceAll("0","").length;
  const C=[...masks].sort((a,b)=>pc(a)-pc(b));
  function hit(C,b){
   if(!C.length)return true;if(!b)return false;
   let row=C[0];
   while(row){const x=row&-row;row^=x;if(hit(C.filter(z=>!(z&x)),b-1))return true;}
   return false;
  }
  let d=0;while(!hit(C,d))d++;counts[d]=(counts[d]??0)+1;
 }
 if(JSON.stringify([reps.length,counts])!==JSON.stringify(expected[k]))throw Error(JSON.stringify([k,reps.length,counts]));
}
```
