# The same two physical wheel unions reverse frequency across three run lengths

In the cap-nine depth-three catalogue, keep the **simultaneous** survival counts at lengths 24,23,22, not three unrelated wheels. There are two exact cross-length signatures:

| Physical union | Surviving marked words at lengths (24,23,22) | Minimum representatives |
| --- | --- | --- |
| 30 sites | (4,8,11) | 4 |
| 32 sites | (5,7,10) | 4 |

The 30-site family is more common by order (log Y)^2. This is the same physical pair of families in the [length-23 seven/eight reversal](https://github.com/eliottcassidy2000/math/blob/cf91e2d555b94398cf6804130466dd338a22ff31/research/gilbreath-length23-mask-multiplicity-nonmonotone-exponents.md): removing one cell reveals four extra words on the smaller carrier and two on the larger carrier; removing the next cell reveals three more on each. In particular the smaller family has fewer words at 24, but more words at both 23 and 22. One need not invent different prime supports to explain each histogram.

For simultaneous phase counts take k shared by all the marked words in all three catalogues (start N+2310k with the odd representative N chosen as usual). A phase of type (4,8,11) means all surviving names in those catalogues have exactly those counts, with no extra names elsewhere. The analogous definition applies to (5,7,10). Both signatures have positive leading coefficients. At the small-wheel cutoff 384 their minimum-union coefficients have ratio 0.829877227478… (30-site numerator), before multiplying by the larger-prime factor favoring the 30-site family.

## A positive closure census, not subtraction of whole histograms

Use the [actual wheel catalogue](https://github.com/eliottcassidy2000/math/blob/0607e2f2d45eb4d8c2e4bf117a3935f379616d65/research/weil-gilbreath-cap-nine-no-length24-through-quadrillion.md). At 24,23,22 the 1155 marked word counts are respectively 132,188,248; prime 13 leaves 40,72,120. Enumerate unions by starting at the empty support and adding one named word. Keep a set of seen physical site unions instead of a list of generating subsets. If an added union exhausts a residue at any prime up through the group diameter, discard it and never extend it: no superset can repair a failed covering residue. For each live union, its closure is *all* named masks it contains.

This is the [positive leading closure law](https://github.com/eliottcassidy2000/math/blob/dec6bfda1a4c472eeb701e08fe2511c7cc007dc7/research/euler-gilbreath-mask-closure-leading-law.md) applied to a vector of multiplicities. At length 23 the minimum *admissible* union with closure eight has size 30, with exactly four representatives. Closure seven needs 32, again exactly four. The overlap groups at length 23 are unchanged when the shared-site threshold is lowered from 25 to 22. Thus any seven or eight length-23 masks contained in a union of at most 32 sites lie in one group (their pairwise overlap is at least 22). It follows that a simultaneous phase of either requested type cannot have a smaller union. At equality its length-23 union is already the *entire* physical union. Testing containment in the ungrouped masks of all three heights gives the two displayed vectors for every one of the eight representatives. Hence these are also all minimum joint representatives, not only lower bounds found in a single group.

Each of these supports is viable at all small primes through 384; above 384 its column count is its cardinality. Conditional on survival of its sites, the cost to exclude any extra word is a relative O(1/log Y), since that word requires at least one more site. There are finitely many masks. Thus each distinct minimum union contributes once with its positive coefficient; larger supports are lower order, and their ratio has the stated two-log advantage. This works for raw common-k phases without normalizing by a particular group count. It uses the [atlas's marked capacity principle](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): the physical support, rather than its list of names, is the object transported across lengths.

## Replay sketch and exact representative checks

The `closure` function below returns [minimum size, small-wheel coefficient, number of minima, sorted minimum supports] for each closure size. The three compilations use thresholds 26,25,24; the joint check is on ungrouped masks. The shifted coordinates, not just the lengths, must be identical.

```js
const catalog=function(L){
const W=1155,D=(a,b,c)=>Math.abs(Math.abs(a-b)-Math.abs(b-c)),valid=Array.from({length:2*W},(_,i)=>[3,5,7,11].every(p=>i%p)),U=x=>valid[(x+W)%W],G=new Map(),R=new Map();
for(let u=0;u<W;u++)if(U(u))for(let a=1;a<=9;a++)for(let b=1;b<=9;b++)for(let c=1;c<=9;c++){let d0=D(a,b,c);if(d0%3||!U(u-c)||!U(u-c-b)||!U(u-c-b-a))continue;
let s=1000*u+100*a+10*b+c;let out=[];for(let d=1;d<=9;d++)if(U(u+d)&&D(b,c,d)%3===0&&D(b,c,d)!==d0){let q=(u+d)%W*1000+100*b+10*c+d;out.push(q);if(!R.has(q))R.set(q,[]);R.get(q).push(s);}G.set(s,out);}
let A=[new Set(G.keys())];for(let i=0;i<L;i++){let B=new Set();for(let u of A[i])for(let v of G.get(u))B.add(v);A.push(B);}
let T=[];function back(k,v,w){if(k){for(let p of R.get(v)??[])if(A[k-1].has(p))back(k-1,p,(v%10)+w);}else{w=String(v%1000)+w;let d=[...w].reduce((s,x)=>s+Number(x),0),total=(Math.floor(v/1000)-Number(w[0])-Number(w[1])-Number(w[2])+W)%W;T.push([w,total,d]);}}
for(let v of A[L])back(L,v,"");return T.sort((a,b)=>a[1]-b[1]||a[0].localeCompare(b[0]));
};
function closure(rows,L,t){
const masks=rows.map(([w,s])=>{let N=2*s%1155;if(!(N%2))N+=1155;let o=[N];for(let g of w)o.push(o.at(-1)+2*+g);return o;});
const todo=new Set(masks.map((_,i)=>i)),G=[];while(todo.size){let S=[[...todo][0]];todo.delete(S[0]);for(let i of S)for(let j of [...todo])if(masks[i].filter(o=>masks[j].includes(o)).length>=t){S.push(j);todo.delete(j);}G.push(S);}
const width=Math.max(...G.map(S=>{let z=S.flatMap(i=>masks[i]);return Math.max(...z)-Math.min(...z);}));
const primes=Array.from({length:width-12},(_,i)=>13+i).filter(x=>{for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true;});
const lead=[],counts=[], unionLayers=[];
for(let S of G){
 const A=[...new Set(S.flatMap(i=>masks[i]))];
 const word=S.map(i=>masks[i].reduce((b,x)=>b|(1n<<BigInt(A.indexOf(x))),0n));
 let known=new Map([[0n,1n]]),run=[0n],dead=new Set;
 const primeMasks=primes.map(p=>[p,A.map(x=>1n<<BigInt(x%p))]);
 const pop=x=>{let c=0;while(x){x&=x-1n;c++;}return c;};
 for(let u of run)for(let w of word){let v=u|w;if(known.has(v)||dead.has(v))continue;
   const I=A.map((z,i)=>i).filter(i=>v&(1n<<BigInt(i)));let C=1n;
   for(let [p,T] of primeMasks){let n=pop(I.reduce((m,i)=>m|T[i],0n));if(n===p){C=0n;break;}C*=BigInt(p-n);}
   if(!C){dead.add(v);continue;}
   known.set(v,C);run.push(v);
 }
 counts.push([S.length,known.size-1,dead.size]);
 for(let [U,C] of known){if(!U)continue;let k=pop(U),j=word.filter(w=>(w&U)===w).length;
 let a=lead[j];const list=A.filter((_,i)=>U&(1n<<BigInt(i))).sort((a,b)=>a-b);if(!a||a[0]>k)lead[j]=[k,C,1,[list]];else if(a[0]===k){a[1]+=C;a[2]++;a[3].push(list);}
 }
}
return {L,width,counts,lead:lead.map(x=>x&&[x[0],String(x[1]),x[2],x[3]])};
}
const make=L=>catalog(L).filter(([w])=>{
 let t=0,S=new Set([0]);for(const g of w){t+=Number(g);S.add(t%13);}return S.size<13;
});
const rows=[make(24),make(23),make(22)];
if(rows.map(s=>s.length).join()!=="40,72,120")throw Error("catalog");
const b=closure(rows[1],23,25), low=closure(rows[1],23,22);
if(JSON.stringify(b.counts)!==JSON.stringify(low.counts))throw Error("cross-group join");
const A=rows.map(rs=>rs.map(([w,s])=>{let N=2*s%1155;if(!(N%2))N+=1155;
 const a=[N];for(const d of w)a.push(a.at(-1)+2*Number(d));return a;}));
for(const [j,n,want] of [[8,30,"4,8,11"],[7,32,"5,7,10"]]){
 let [k,W,count,S]=b.lead[j];if(k!==n||count!==4)throw Error("minimum");
 for(const U of S)if(A.map(m=>m.filter(a=>a.every(x=>U.includes(x))).length).join()!==want)
    throw Error("joint closure");
}
console.log(Number(b.lead[8][1])/Number(b.lead[7][1]));
```

This is a joint local phase law, not an assertion of simultaneous prime runs.
