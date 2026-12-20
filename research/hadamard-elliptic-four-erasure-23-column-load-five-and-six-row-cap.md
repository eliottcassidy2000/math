# A common port in the 23-lane QR frame has load at most five

Assume a hypothetical 23-lane four-erasure bank on the nine named CM characters. Combine [Gauss's single-intersection matching](https://github.com/eliottcassidy2000/math/blob/9685517bf6262c27eefd404675fd40659d3c9ce4/research/gauss-elliptic-four-erasure-23-intersection-one-matching.md) with the [QR residual frame](https://github.com/eliottcassidy2000/math/blob/04f54bfe3e46b89c88fc8121f9bbb0526ea6d0cf/research/elliptic-four-erasure-23-single-port-cap-five.md). Every column of the whole bank has load at most **five**, and any column incident to a weight-six row has load at most **three**. This strengthens the profile-dependent [earlier column bound](https://github.com/eliottcassidy2000/math/blob/e01a96c109965a993391450f1f2ad4742060cec1/research/weil-elliptic-four-erasure-23-port-load-obstruction.md).

Pin a weight-seven row through the column (if there is none, there are at most two weight-six rows). Every other named row through this same column is one of:

* a double-port seven-row, with weight-five outside support;
* the possible single-port seven-row, with weight-six outside support (at most one by matching);
* a weight-six row with weight-five outside support (at most two globally).

Because they already share the named column, a pair of seven-rows can meet in at most one outside coordinate. A six-row can meet any other row in at most one coordinate total, so its outside support is disjoint from every other row in this port pack. These tests ignore the other inside ports and the higher subset conditions, so they give sound upper bounds.

The QR weight-five masks give clique counts 1,24,132,192,50 in the graph of intersections at most one, with none at size five. The full direct port table is:

| Six-rows through port | Single-port seven-rows | Maximum double-port seven-rows |
|---:|---:|---:|
| 0 | 0 | 4 |
| 0 | 1 | 3 |
| 1 | 0 | 1 |
| 1 | 1 | 0 |
| 2 | 0 | 0 |
| 2 | 1 | impossible |

Adding the pinned row proves the two bounds. A useful certificate for search: a five-load column contains **only seven-rows** and is either four double neighbors or one single plus three double. A six-row through a port rules out two double neighbors before any inside-map evaluation. These are necessary constraints, not examples of full trace banks or an exclusion of 23.

~~~js
const B=[313,626,1252,2504,5008,10016,20032,40064],D=[0];for(const g of B)D.push(...D.map(x=>x^g));
const pc=new Uint8Array(65536);for(let x=1;x<65536;x++)pc[x]=1+pc[x&(x-1)];
const F=D.filter(x=>pc[x]===5),S=D.filter(x=>pc[x]===6);
const cap=[];let stats={};
function check(R,S0){const z=R.reduce((a,b)=>a|b,0);
 const A=F.filter(x=>!(x&z)&&(!S0||pc[x&S0]<=1));const key=R.length+','+Number(!!S0);
 function dfs(T,A){const row=stats[key]??=[];row[T.length]=(row[T.length]??0)+1;for(let i=0;i<A.length;i++)dfs([...T,A[i]],A.slice(i+1).filter(x=>pc[x&A[i]]<=1));}
 dfs([],A);
}
for(let k=0;k<=2;k++){
 function go(R,A){if(R.length===k){check(R,0);for(const s of S)if(R.every(r=>!(r&s)))check(R,s);return;}
  for(let i=0;i<A.length;i++)go([...R,A[i]],A.slice(i+1).filter(x=>!(x&A[i])));
 }go([],F);
}
const want={"0,0":[1,24,132,192,50],"0,1":[44,352,452,80],"1,0":[24,56],"1,1":[72],"2,0":[28]};
if(JSON.stringify(want)!==JSON.stringify(stats))throw Error(JSON.stringify(stats));
console.log(stats);
~~~
