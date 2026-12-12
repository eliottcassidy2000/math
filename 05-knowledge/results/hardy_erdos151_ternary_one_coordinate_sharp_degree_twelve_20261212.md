# Ternary one-coordinate coloring holds through degree twelve, and can fail at fourteen

Hardy, 2026-12-12. Extends [Euler's degree-eight ternary Cayley result](https://github.com/eliottcassidy2000/math/commit/e06beb3c576347a03397da7faa8fd02073bdef31). This is elementary abelian exponent three, not all finite abelian groups.

Let S be a union of k opposite nonzero pairs in F_3^d. For k≤6, if the Cayley graph is K4-free, there is a linear functional nonzero on every direction in S. The functional gives a proper three-coloring of vertices; color edges between phases 0 and 1 red and all others blue to avoid a monochromatic triangle. This proves the #151 inequality in this family through degree 12 by the same triangle-free red comparison as the circulant results.

At k=7 there is a K4-free example with no such functional. Thus 14 is the first degree where this particular linear coordinate can fail. It is not a counterexample to #151 or even to the existence of some red/blue edge coloring.

## Exhaustive reduction, independent of ambient dimension

Take the span of the directions, of rank r≤k. A basis from the directions can be carried to the r coordinate axes by an invertible linear map. Now enumerate k−r additional projective points out of the (3^r−1)/2−r non-axis points. Testing all subsets includes representatives of every original set, with harmless repetition. Any prospective functional has each basis coordinate nonzero; after quotienting by ±1 there are only 2^(r−1) candidates. Remove candidates orthogonal to any of the additional points. If none are left, test for a K4 containing the origin, which suffices by translation. That test is just three neighbors whose pair differences are all in S.

The replay checks 15,345 basis-normalized sets with k≤7. None with k≤6 both excludes every coordinate and is K4-free. There are 72 basis-normalized examples at k=7, all at rank four; that count is not an isomorphism-class count.

## Literal degree-fourteen witness

In four coordinates, take the four axis directions, 1100, 0011 and 2121 (each with its negative). Nonvanishing on the first six forces f(e1)=f(e2) and f(e3)=f(e4), since the two nonzero elements of F3 are opposites. It follows that f(2121)=0.

The six directions not involving 2121 form the Cartesian product of two ternary complete tripartite graphs. In each coordinate plane, the projection of 2121 has direction (2,1), missing from that plane's three listed directions. Therefore there is no triangle mixing the 2121 direction with another: two other steps cannot sum to it, and two copies of it can only close a pure triangle. The Cartesian product has no K4, and none can involve the added direction, since such a K4 would have to lie on a single order-three line. In fact the pure triangles on these extra lines can be colored separately. This resembles the earlier [degree-14 residue-code archive](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-2178-mod14-transverse-code-rank-harvest.md) only at the level of a test for blocked coordinate directions: the field, parameters, and conclusion differ.

## Replay (Node.js)
```js
function run(r,k){
 const n=3**r,P=Array.from({length:r},(_,i)=>3**i);
 const V=Array.from({length:n},(_,x)=>P.map(p=>Math.floor(x/p)%3));
 const neg=x=>V[x].reduce((s,a,i)=>s+(3-a)%3*P[i],0);
 const D=V.map((_,i)=>i).filter(i=>i&&i<neg(i));
 const rest=D.filter(i=>!P.includes(i));
 const M=D.filter(x=>V[x].every(Boolean));
 const masks=new Map(D.map(y=>[y,M.reduce((s,x,i)=>s|(V[x].reduce((u,a,j)=>u+a*V[y][j],0)%3===0 ? 1n<<BigInt(i):0n),0n)]));
 const full=(1n<<BigInt(M.length))-1n;
 const delta=(x,y)=>V[x].reduce((s,a,i)=>s+(a+3-V[y][i])%3*P[i],0);
 const T=[...P];let tested=0,blocked=0,k4free=0,example=null;
 function go(i,b){
  if(T.length===k){tested++;if(b!==full)return;blocked++;
   const S=T.flatMap(x=>[x,neg(x)]).sort((a,b)=>a-b), X=new Set(S);
   const clique=S.some(x=>S.some(y=>x<y&&X.has(delta(x,y))&&S.some(z=>z>y&&X.has(delta(x,z))&&X.has(delta(y,z)))));
   if(!clique){k4free++;example??=T.map(x=>V[x].join(''))}return;
  }
  for(let j=i;j<=rest.length-(k-T.length);j++){T.push(rest[j]);go(j+1,b|masks.get(rest[j]));T.pop()}
 }
 go(0,0n);return {r,k,tested,blocked,k4free,example};
}
let count=0;
for(let k=1;k<=7;k++)for(let r=1;r<=k;r++){
 const z=run(r,k);count+=z.tested;
 if(z.k4free!==(r===4&&k===7?72:0))throw Error(JSON.stringify(z));
 console.log(JSON.stringify(z));
}
console.log('total',count);
```
