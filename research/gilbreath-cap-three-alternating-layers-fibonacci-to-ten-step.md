# Cap-three Gilbreath rows: Fibonacci through ten-step Fibonacci

The [alternating-parity theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/0128aeafa24d5032c9ba5d064a26a56f0763f5ae/abstract-concepts/gilbreath-alternating-parity-wall-zeckendorf-bijection.md) says that an alternating-parity row is safe exactly when it starts at 0 or 1 and all adjacent differences are 1. Here we count safe capped rows whose r-th fold alternates, instead of demanding alternation at the input.

Let a be a word in {0,1,2,3} of length n≥r+1 and D be adjacent absolute difference. Require the left boundary to stay ≤1 through depth r, and D^(r+1)a to be the all-ones row (the empty condition at n=r+1). By the alternating theorem this is precisely safety with an alternating row at depth r; from the all-ones row onward everything vanishes. For n≥r+2 distinct r give disjoint certificates, since an all-ones row becomes all-zero.

For **every length**, at each r=0,...,8, the counts satisfy the (r+2)-step Fibonacci recurrence after the initial r+2 values. At r=0 the sequence starts 2,3,5,8,…; at r=1 it starts 5,9,17,31,57,…; at r=2 it starts 16,31,61,117,225,… (index n=r+1). At r=8 there are 13,346 reachable right-edge states, but only ten transition classes. The finite state proof establishes the recurrence for all n at these r; extending the quotient theorem to all depths is a conjecture, not assumed.

## Right-edge transfer and certificate

Store the rightmost entry at each depth 0,...,r in a vector x. When a symbol y0 is appended, use y_(i+1)=|y_i−x_i| through i=r. Keep exactly the transitions with y_(r+1)=1. The starting states come from all length-(r+1) words with the stated left-boundary test, with multiplicity. No retained state can hide a boundary violation: the left boundary through depth r is already fixed; later entries at depth r+1 are tested one at a time.

The exact partition below finds, at each checked r, the following quotient: class 0 goes only to 1; class j with 1≤j≤r goes to 1 and j+1; the last class r+1 goes to 0 and 1. This branching is the capped analogue of the no-adjacent Zeckendorf rule. In the quotient, all vertices except class 0 have an edge to 1. There is precisely one first-return path to 1 of each length 1,…,r+2, and no other first-return path. Thus its characteristic polynomial is λ^(r+2)−λ^(r+1)−…−1 (equivalently, expand the determinant along the directed chain). This gives the recurrence regardless of how the verified initial multiplicity is distributed. Index 0 states and the tied states are not freely interchangeable; only the counts of each permitted next class are equal.

```js
function right(a){let v=[a.at(-1)];while(a.length>1){a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));v.push(a.at(-1));}return v;}
const sizes=[4,14,44,128,350,914,2298,5608,13346];
const totals=[2,5,16,58,222,869,3438,13672,54518];
for(let r=0;r<=8;r++){
 const map=new Map, v=[], E=[], vals=[];
 function id(x){let k=x.join("");if(!map.has(k)){map.set(k,map.size);vals.push(x);v.push(0);}return map.get(k);}
 function add(x){if(x.length===r+1){if(right([...x].reverse()).every(a=>a<=1))v[id(right(x))]++;return;}for(let i=0;i<4;i++)add([...x,i]);}
 add([]);
 for(let i=0;i<vals.length;i++){const old=vals[i];E[i]=[];for(let a=0;a<4;a++){let x=[a];for(const b of old)x.push(Math.abs(b-x.at(-1)));if(x.pop()===1)E[i].push(id(x));}}
 let cl=Array(E.length).fill(0);
 for(;;){const m=new Map;const cc=E.map(e=>{let s=e.map(j=>cl[j]).sort((a,b)=>a-b).join(",");if(!m.has(s))m.set(s,m.size);return m.get(s);});if(cc.every((x,i)=>x===cl[i]))break;cl=cc;}
 if(vals.length!==sizes[r]||v.reduce((a,b)=>a+b)!==totals[r]||Math.max(...cl)!==r+1)throw Error("counts");
 for(let i=0;i<E.length;i++){
  const j=cl[i], want=j===0?"1":j===r+1?"0,1":"1,"+(j+1);
  if(E[i].map(x=>cl[x]).sort((a,b)=>a-b).join(",")!==want)throw Error("quotient");
 }
}
```

This counts explicit safe synthetic rows on a growing sequence of alternating layers. It does not force a real prime gap row to hit one. A useful next question is whether the right-edge quotient admits an explicit coordinate uniform in r, which could replace the state census altogether.
