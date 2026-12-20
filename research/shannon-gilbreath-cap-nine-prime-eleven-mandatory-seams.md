# Why prime 11 kills every recurrent cap-nine depth-three route

The [28-cell wheel calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/c7498d876d22b8edb768f9b46cc3ed1e6b052e29/abstract-concepts/gilbreath-depth-three-positive-cap-nine-wheel-cutoff.md) observes a cycle modulo 105 and no cycle modulo 1155. We can explain the loss directly without building the product graph. In each recurrent component at 105, prime 11 kills *every pair of consecutive complete laps*, regardless of which branches are taken.

Use the same last-three-gap graph and half-gap units. The only recurrent components are in residue branch 0, with (vertices, internal arcs) (61,74),(61,74),(29,30),(29,30). A mandatory seam residue r is one for which no internal arc jumps strictly over r in periodic coordinates: for every internal edge carrying gap d with starting residue u, (r−u mod 105) is not in {1,…,d−1}. A lifted path crossing a complete 105-period within the component must then visit each such residue at its named position. Reducing those mandatory residues modulo 11 gives the four sets
```
0,1,2,4,8,9,10
2,4,5,6,7,8,9
0,1,2,4,5,8,9
1,2,4,5,6,8,9
```
Each set S satisfies S ∪ (S+105) = Z/11. Consequently a route that completes two consecutive periods encounters a forbidden zero no matter what its starting phase is. An infinite route in a lifted finite graph would eventually remain inside a single projected recurrent SCC, so none exists. This explains acyclicity, not the exact longest surviving path, which also depends on incomplete laps and entry/exit states.

## Replay on the 105-wheel

```js
const build=(R)=>{
const W=105,G=new Map(),mod=x=>(x%W+W)%W,gcd=(a,b)=>b?gcd(b,a%b):a,unit=x=>gcd(mod(x),W)===1,D=(a,b,c)=>Math.abs(Math.abs(a-b)-Math.abs(b-c)),id=(u,a,b,c)=>u*1000+100*a+10*b+c;
for(let u=0;u<W;u++)if(unit(u))for(let a=1;a<=9;a++)for(let b=1;b<=9;b++)for(let c=1;c<=9;c++)if(unit(u-c)&&unit(u-c-b)&&unit(u-c-b-a)&&D(a,b,c)%3===R){let out=[];for(let d=1;d<=9;d++)if(unit(u+d)&&D(b,c,d)%3===R&&D(a,b,c)!==D(b,c,d))out.push([id(mod(u+d),b,c,d),d]);G.set(id(u,a,b,c),out);}
let I=new Map(),L=new Map(),stack=[],on=new Set(),c=0,groups=[];
function go(v){I.set(v,c);L.set(v,c++);stack.push(v);on.add(v);
for(let [w]of G.get(v)){if(!I.has(w)){go(w);L.set(v,Math.min(L.get(v),L.get(w)));}else if(on.has(w))L.set(v,Math.min(L.get(v),I.get(w)));}
if(L.get(v)===I.get(v)){let arr=[],w;do{w=stack.pop();on.delete(w);arr.push(w);}while(w!==v);if(arr.length>1)groups.push(arr);}}
for(let v of G.keys())if(!I.has(v))go(v);
return {states:G.size,groups:groups.map(a=>{const S=new Set(a);return {states:a.sort((a,b)=>a-b),edges:a.flatMap(v=>G.get(v).filter(([w])=>S.has(w)).map(([w,d])=>[v,w,d]))};})};
};
function mod(a,q){return (a%q+q)%q;}
for(let R=0;R<3;R++) for(const g of build(R).groups){
 const seams=[...new Set(g.states.map(v=>Math.floor(v/1000)))].filter(r=>
   g.edges.every(([v,w,d])=>{const k=mod(r-Math.floor(v/1000),105);return k===0||k>=d;}));
 const S=new Set(seams.map(x=>x%11));
 if(new Set([...S,...[...S].map(r=>(r+105)%11)]).size!==11)throw Error("phase coverage");
 console.log(R,g.states.length,g.edges.length,seams,[...S].sort((a,b)=>a-b));
}
```

The [marked Collatz return](https://github.com/eliottcassidy2000/math/blob/7d4a8cea3c7cfc17553cd1219989219c8653fccd/04-computation/experiments/collatz_bott_marked_periodicity_20261007d.py) is an exact conceptual analogue: the projected cycle is insufficient; its displacement and the internal sites together determine survival in the lift. This is an admissible-wheel obstruction, not a claim that a maximum route is attained on primes.
