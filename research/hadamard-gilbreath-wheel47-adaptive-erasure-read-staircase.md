# Adaptive gap checks with one erasure: 25 attempts instead of 50 at row 80

Use the same actual-row certification and wheel as the [fixed-bank staircase](https://github.com/eliottcassidy2000/math/blob/7b6a9c5b8febd6dab446687de0372ace531ddcf0/research/heraclitus-gilbreath-wheel47-exact-read-deadline-and-erasure-staircase.md). One named exact raw gap report can be erased, this is announced, and a site cannot be reread. Only the actual tape must be accepted, and no tape giving a wrong row may be accepted. An observed nonactual magnitude may be rejected immediately. Thus on acceptance the information is exactly the set of successful sites, and every minimal bad support must be hit.

| First row at this budget | No faults | One adaptive erasure |
|---:|---:|---:|
| 80 | 23 | 25 |
| 81 | 21 | 23 |
| 83 | 20 | 22 |
| 84 | 18 | 20 |
| 86 | 17 | 19 |
| 88 | 14 | 16 |
| 89 | 13 | 15 |
| 90 | 11 | 13 |
| 92 | 10 | 12 |
| 94 | 9 | 11 |
| 96 | 7 | 9 |
| 97 | 5 | 7 |
| 108 | 5 | 6 |
| 110 | 4 | 5 |
| 114 | 3 | 4 |
| 116 | 2 | 3 |
| 118 | 1 | 2 |
| 128 | 0 | 0 |

At row 80 the correction to pairs remains three reads: the pair-only observer would say 22 with feedback, rather than 25. Feedback saves 25 attempts over the optimal fixed bank of 50. From row 108 the price of one erasure is only one extra attempt, rather than two, until the deadline 128 is reached without raw reads.

## Component lemma

For local hypergraph H, let tau(U,A) be the minimum number of successful available vertices to extend the current successful set U to a transversal, with available sites A. With one erasure still available, query v. On erasure, finish with tau(U,A minus v) more reports; on success, continue on U union v with the erasure still live. The optimal minimax recurrence takes 1 plus the larger continuation and minimizes over v. This also gives an ordinary-optimal version by requiring each successful query to lower the no-fault remaining cover number by one.

For disjoint components with ordinary costs a_i and local adaptive costs b_i, a universal lower bound is sum(a_i)+max(b_i-a_i). To see it, adversarially spend the erasure in a selected component and give truthful answers in all others. The projected strategy in that component needs b_i attempts on some branch while all other components still need a_j each. If each component has a b_i-policy whose no-erasure path uses exactly a_i, the bound is attained: process components in any order; after the erasure switch all later components to ordinary optimal covers. The exact replay finds that local condition at every row 80 through 128. The same method permits excess honest cost as a separate optimization variable when that condition fails; we do not claim equality for all hypergraphs.

## Replay

Use the excursion compiler from the [order-eight note](https://github.com/eliottcassidy2000/math/blob/8894203d7b67ef97c74e0b7241e99ce5c4c77160/research/hadamard-gilbreath-wheel47-higher-order-obstruction-lifetimes.md). Before each group tally, collect `for(const [v,d] of records)if(d>=81)L.push([groups,d,v]);` in a global array L. This gives 4,147 local lifetime records. Reducing to minimal clauses before creating bit masks is important. The solver below returns the full and pair-only staircases; throughout the full staircase lo equals hi.

```js
function calc(L){
const group=new Map;for(const [g,d,S] of L){if(!group.has(g))group.set(g,[]);group.get(g).push([d,S]);}
function sub(x){let n=0;while(x){x&=x-1;n++;}return n}
function one(t,rec,pairOnly){
 let T=rec.filter(([d,S])=>d>t&&(!pairOnly||S.length===2)).map(x=>x[1]);if(!T.length)return [0,0,0,0];
 T.sort((a,b)=>a.length-b.length);const G=[];for(const t of T)if(!G.some(s=>s.every(v=>t.includes(v))))G.push(t);T=G;
 const V=[...new Set(T.flat())],M=(1<<V.length)-1;if(V.length>=20)throw Error('too big');
 let E=[...new Set(T.map(S=>S.reduce((z,i)=>z|(1<<V.indexOf(i)),0)))].sort((a,b)=>sub(a)-sub(b));
 E=E.filter((e,i)=>!E.slice(0,i).some(f=>(e&f)===f));
 const tm=new Map;
 function h(U,A=M){const k=U*(M+1)+A;if(tm.has(k))return tm.get(k);
  const F=E.find(e=>!(e&U));if(F===undefined)return 0;let b=F&A&~U,z=Infinity;
  while(b){let i=b&-b;b^=i;z=Math.min(z,1+h(U|i,A));}tm.set(k,z);return z;
 }
 function solve(constrain){
  const H=new Map;
  function f(U){const v=h(U);if(v===0)return 0;if(H.has(U))return H.get(U);
  let b=M&~U,z=Infinity;
  while(b){let i=b&-b;b^=i;if(constrain&&h(U|i)!==v-1)continue;
    z=Math.min(z,1+Math.max(h(U,M^i),f(U|i)));}
  H.set(U,z);return z;
  }
  return f(0);
 }
 return [h(0), solve(false), solve(true),V.length];
}
return [false,true].map(pairOnly=>Array.from({length:49},(_,i)=>{const t=80+i;
 let base=0,lo=0,hi=0,active=0;const gaps=[];
 for(const [g,L] of group){const [a,b,c,n]=one(t,L,pairOnly);base+=a;if(a)active++;
 let x=b-a,y=c-a;if(y>x)gaps.push([g,a,b,c,n]);lo=Math.max(lo,x);hi=Math.max(hi,y);}
 return {t,base,lo:base+lo,hi:base+hi,active,gaps};
}));
}
const result=calc(L);
if(result[0][0].lo!==25||result[1][0].lo!==22||result[0][28].lo!==6||result[0][30].lo!==5||
   result.some(R=>R.some(x=>x.hi!==x.lo))) throw Error("adaptive staircase");
```

Finite linked-wheel observation result, not a proof of prime adjacency or infinite renewal.
