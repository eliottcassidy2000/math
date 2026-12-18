# The mixed first-25 clocks keep their multiplier classes

The [prime-power classification](./first-25-prime-power-tournament-frame-collapse-general.md) lets one relabel successive digit layers independently. The two mixed odd orders through 25, 15 and 21, behave differently: **no two multiplier classes merge** as unmarked tournaments. At 15 there are 128 labelled rules and 16 unmarked types; at 21 there are 16 labelled rules and four unmarked types.

The exact count below starts from maximal allowed odd multiplier symmetry and quotients by every unit, then tests isomorphism without imposing any arithmetic condition. By target translation, the comparison may fix 0. Backtracking assigns the next vertex with the smallest feasible target set, checking all directed edges to already assigned vertices. A separate full count with the same search gives the stabilizer of 0 and hence the automorphism order. No general squarefree circulant classification is required.

| Order | Classes with no residue-block lexicographic decomposition | Decomposable classes |
|---|---|---|
| 15 | 14 with group order 15 | regular pentagon over directed triangles (1215); directed triangle over regular pentagons (375) |
| 21 | two with group order 63 | directed triangle over Paley(7) (27783); Paley(7) over directed triangles (45927) |

For the displayed residue-block decompositions, constancy of the difference rule on the nonzero fibers modulo 3, 5, or 7 is an exact test that a quotient arc determines all the interblock arcs. The orders of the four block examples also follow from independent within-block automorphisms. In contrast, each of the mixed classes without that decomposition has no extra automorphisms over the obvious arithmetic group: the translation group times the odd multiplier group has order 15 or 63 respectively and accounts for the entire enumerated order. This is why the first two mixed clocks do not follow the digit-frame collapse at 9 or 25.

```js
function atlas(n){
 const gcd=(a,b)=>b?gcd(b,a%b):a,U=Array.from({length:n},(_,i)=>i).filter(i=>gcd(i,n)===1),H=U.filter(a=>{let x=a,k=1;while(x!==1){x=x*a%n;k++;}return k%2===1;});
 const P=[],used=new Set();for(let i=1;i<n;i++)if(!used.has(i)){const Q=[...new Set(H.map(h=>i*h%n))];for(let j of Q){used.add(j);used.add(n-j);}P.push(Q);}
 const W=Array.from({length:2**P.length},(_,s)=>P.flatMap((q,i)=>q.map(j=>s>>i&1?n-j:j)).sort((a,b)=>a-b));
 const key=x=>x.join(','), mul=x=>U.map(a=>key(x.map(d=>a*d%n).sort((b,c)=>b-c))).sort()[0],R=[...new Map(W.map(x=>[mul(x),x])).values()];
 function iso(x,y,count=false){const A=new Set(x),B=new Set(y);let C=[[0,0]];
  function F(mask){if(C.length===n)return 1;let i=-1,V;
  for(let j=1;j<n;j++)if(!C.some(a=>a[0]===j)){const v=[];for(let t=1;t<n;t++)if(!(mask>>t&1)&&C.every(([u,w])=>A.has((j-u+n)%n)===B.has((t-w+n)%n)))v.push(t);if(!V||v.length<V.length){V=v;i=j;}if(!V.length)return false;}
  let z=0;for(let t of V){C.push([i,t]);const w=F(mask|1<<t);C.pop();if(w&&!count)return true;z+=w;}return z;}
 return F(1);}
 const S=[];for(const x of R){let s=S.find(a=>iso(x,a[0]));if(s)s.push(x);else S.push([x]);}
 return {n, H, label:W.length, arithmetic:R.length, graph:S.length, aut:S.map(s=>n*iso(s[0],s[0],true)),fibers:S.map(s=>s.length), reps:S};
}
for(const [n,want,orders] of [[15,16,[...Array(14).fill(15),375,1215]],[21,4,[63,63,27783,45927]]]){
 const a=atlas(n);
 if(a.arithmetic!==want||a.graph!==want||a.aut.sort((a,b)=>a-b).join()!==orders.join())throw Error(JSON.stringify(a));
}
```
