# The eight-mark fixed bank costs fourteen pair reads

[Littlewood's two-partition criterion](https://github.com/eliottcassidy2000/math/blob/a2e461e9709a029192fcc86cc393ab4354968a00/research/littlewood-dark-circle-universal-fixed-bank-grid-obstruction.md) closed the first four sizes. The next universal fixed minimum is **14 at n=8**: a wheel works, and no 13-edge bank does. Its bad inputs can already be realized on a common **128-mark uniform alternating clock**, with identical singleton jets.

## Exact finite test

For each edge, choose whether its endpoints agree in u=y−x or v=y+x, with positions taken modulo 1. Connected components in each color give the row and column partitions. If either partition is constant, its choice would force congruence. If a cell contains three labels, two coincide since 2x=v−u fixes at most two positions. Conversely, if both partitions are nonconstant and every cell holds at most two labels, the edge assignment certifies ambiguity.

The converse even works on a finite rational grid: indexing rows and columns from zero, assign u_r=r/64 and v_s=8s/64. Set x=(v−u)/2 and y=(v+u)/2, adding half to both for the second occupant of a cell. The signed differences and sums of the integer numerators are injective across cells; their ranges have width at most 63, so half-shifts cause no collisions. Both configurations lie on the 128-point phase grid, are individually distinct and are not congruent. The uniform recurrence with period boundary at 256 sites, wave alternating at odd indices and zero at even indices, realizes this observation model using selected marks. All singleton jets are identical independently of where those eight marks sit.

Every graph that works has degree at least three, by reflecting a degree-at-most-two label about a line fixing its neighbors. Thirteen edges on eight labels therefore leave exactly the degree sequences (5,3,3,3,3,3,3,3) or (4,4,3,3,3,3,3,3). Relabeling equal-degree vertices lets us fix the first vertex's neighbor subset by its count in each degree class. Among the remaining labeled graphs, **460** and **865** candidates respectively all admit the grid obstruction. Any smaller bank would extend to 13 edges and hence also fail. A wheel uses 14 edges by the [anchor-first fixed-bank proof](https://github.com/eliottcassidy2000/math/blob/d93baa3de26d1fea47d809ace0421db1cd32c27a/research/riemann-dark-circle-anchor-first-reading-budget.md).

## Exact replay

No floating-point distance comparison is used. The extra cubic family is a redundant check with 553 inputs.

```js

function ambiguity(n,E){
 let root=(p,x)=>{while(p[x]!==x)x=p[x];return x};
 for(let b=1;b<(1<<(E.length-1));b++){
  const P=[Array.from({length:n},(_,i)=>i),Array.from({length:n},(_,i)=>i)];
  E.forEach(([i,j],k)=>{const p=P[(b>>k)&1];p[root(p,i)]=root(p,j)});
  let seen=new Map(),cs=[new Set(),new Set()],ok=true;
  for(let i=0;i<n;i++){let a=root(P[0],i),c=root(P[1],i),key=n*a+c;cs[0].add(a);cs[1].add(c);let count=(seen.get(key)||0)+1;if(count>2){ok=false;break}seen.set(key,count)}
  if(ok&&cs[0].size>1&&cs[1].size>1)return b;
 }
 return 0;
}

function search(D){
 let n=D.length,E=[],ct=0,pass=0,ex;
 const d=D.slice(), target=D.reduce((a,b)=>a+b)/2;
 function row(i){
   while(i<n&&d[i]===0)i++;
   if(i===n){ct++;if(!ambiguity(n,E)){pass++;ex??=E.map(e=>e.slice())}return}
   let c=d[i];if(c<0)return;d[i]=0;
   function pick(j,k){
     if(k===0){row(i+1);return}
     for(;j<=n-k;j++)if(d[j]){d[j]--;E.push([i,j]);pick(j+1,k-1);E.pop();d[j]++}
   }
   pick(i+1,c);d[i]=c;
 }
 // By relabeling, it suffices that the first vertex has the specified number of neighbors in each other degree class.
 let groups=[...new Set(D.slice(1))].map(x=>D.map((y,i)=>x===y&&i>0?i:0).filter(Boolean));
 function first(g,k){
   if(g>=groups.length){if(!k)row(1);return}
   for(let m=0;m<=Math.min(k,groups[g].length);m++){
     let ends=groups[g].slice(0,m);for(let j of ends){d[j]--;E.push([0,j])}
     first(g+1,k-m);
     for(let j of ends){d[j]++;E.pop()}
   }
 }
 d[0]=0;first(0,D[0]);
 return {D,ct,pass,ex};
}
console.log([search([3,3,3,3,3,3,3,3]),search([5,3,3,3,3,3,3,3]),search([4,4,3,3,3,3,3,3])]);

```
