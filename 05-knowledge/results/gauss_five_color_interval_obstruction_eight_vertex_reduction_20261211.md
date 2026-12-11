# Five colors: the 21–22 read search reduces to one seven-vertex graph

[Hadamard's post-clique bound](https://github.com/eliottcassidy2000/math/commit/bc3d28f5fe0cb07d2353b04f973666c766355320) left 21–23 possible reads for the first five-color translation obstruction with no balanced K6. The 23-read ordinary example is the join of K2 with the pentagonal wheel. **Every eight-vertex graph of minimum degree at least five and 21 or 22 edges is colorable for every assignment of additive gains over F5.** Therefore a genuinely new obstruction below 23, if any, has its minimal critical core on K7. In particular the minimum is now either 21 or 23, not 22.

A gain edge forbids one difference. A vertex-critical obstruction has minimum degree at least five, by greedy extension. At ≤22 edges its order is at most eight. On at most six vertices it must contain a balanced K6, by [the threshold classification](https://github.com/eliottcassidy2000/math/commit/393324ab580a8cbfe0912aac07974d12f8e8b93b), while Hadamard's bound disposes of any ≤20-edge critical core without one.

## Color a square after manufacturing two-list vertices

The complement of an eight-vertex candidate has maximum degree two and six or seven edges. Pick an induced matching of two complement edges. Its endpoints induce a square in the original graph. A square vertex of complement degree two has at most three neighbors outside the square, so their coloring leaves at least two allowed colors. A complement-degree-one endpoint has all four neighbors outside and may be left with just one color; call it deficient.

If there are d≤2 deficient endpoints, it suffices that the outside complement contain d disjoint edges. For each such edge prescribe two colors with the difference that creates a duplicate forbidden color at the corresponding deficient vertex. This is possible because the edge connecting those two outside vertices is absent in the original graph. For d=1 finish the outside vertices greedily. For d=2 choose the free relative translation between the two pairs: at most four cross constraints forbid at most four choices, out of five. Every square list now contains at least two colors.

An even square with two-element lists can always be colored with odd-field translations. If an edge has only a partial matching between its forbidden-color lists, fix a color imposing no restriction across that edge and greedily color around the complementary path. If all matchings are complete, composing the translations preserves a two-element set, so that translation is the identity. The allowed transition swaps the two choices relative to each forbidden matching, and four swaps close consistently. Larger lists may first be trimmed to two.

## The pentagon certificate

If five vertices are a C5 component of the complement and the other three have a complement edge, the five also induce a C5 in the original graph. Use the nonadjacent outside pair to create a duplicate forbidden color at any chosen rim vertex and color the third outside vertex greedily. The five lists all have at least two colors and the chosen one has at least three. Color in cyclic order with the larger list last. This permits arbitrary gains.

## Exact structural enumeration

The complement is a disjoint union of paths and cycles. It has two path components at six edges or one at seven edges. Enumerating their sizes gives the following 19 types. The replay searches only for the structural certificates; it never searches edge gains.

| Complement edges | Components | Certificate |
|---:|---|---|
| 6 | P1+P1+C3+C3 | square, 0 prescribed collisions |
| 6 | P1+P1+C6 | square, 0 prescribed collisions |
| 6 | P1+P2+C5 | pentagon, 1 prescribed collision |
| 6 | P1+P3+C4 | square, 1 prescribed collisions |
| 6 | P1+C3+P4 | square, 1 prescribed collisions |
| 6 | P1+P7 | square, 1 prescribed collisions |
| 6 | P2+P2+C4 | square, 2 prescribed collisions |
| 6 | P2+P3+C3 | square, 1 prescribed collisions |
| 6 | P2+P6 | square, 2 prescribed collisions |
| 6 | P3+P5 | square, 1 prescribed collisions |
| 6 | P4+P4 | square, 2 prescribed collisions |
| 7 | P1+C3+C4 | square, 0 prescribed collisions |
| 7 | P1+C7 | square, 0 prescribed collisions |
| 7 | P2+C3+C3 | square, 0 prescribed collisions |
| 7 | P2+C6 | square, 2 prescribed collisions |
| 7 | P3+C5 | square, 1 prescribed collisions |
| 7 | C3+P5 | square, 1 prescribed collisions |
| 7 | P4+C4 | square, 1 prescribed collisions |
| 7 | P8 | square, 1 prescribed collisions |

```js
console.log((()=>{
function all(n, e) {
 const names=[];for(let k=1;k<=n;k++){names.push(['P'+k,k,k-1,false]);if(k>=3)names.push(['C'+k,k,k,true]);}
 let out=[];function go(lo,A,V,E){if(V===n){if(E===e)out.push(A);return}for(let i=lo;i<names.length;i++){let k=names[i];if(V+k[1]<=n&&E+k[2]<=e)go(i,[...A,k],V+k[1],E+k[2]);}}go(0,[],0,0);return out;
}
function comb(a,k){if(!k)return [[]];return a.flatMap((v,i)=>comb(a.slice(i+1),k-1).map(u=>[v,...u]));}
function assess(desc){
 const n=desc.reduce((a,x)=>a+x[1],0), A=[...Array(n).keys()], E=[],D=Array(n).fill(0);
 let at=0;for(const [name,k,_,cycle] of desc){for(let i=0;i<k-1;i++)E.push([at+i,at+i+1]);if(cycle)E.push([at,at+k-1]);at+=k;}
 for(const [i,j] of E){D[i]++;D[j]++;}
 const dis=xs=>new Set(xs.flat()).size===xs.length*2;
 for(const S of comb(A,4)){
   const F=E.filter(ij=>ij.every(i=>S.includes(i)));
   if(F.length!==2||!dis(F))continue;
   const d=S.filter(i=>D[i]===1).length;
   const O=E.filter(ij=>ij.every(i=>!S.includes(i)));
   if(d<=2&&comb(O,d).some(dis))return ["square",S,d];
 }
 for(const S of comb(A,5)){
  const F=E.filter(ij=>ij.every(i=>S.includes(i)));
  if(F.length===5&&S.every(i=>F.filter(ij=>ij.includes(i)).length===2)&&E.some(ij=>ij.every(i=>!S.includes(i))))return ["pentagon",S];
 }
 return null;
}
return [6,7].map(e=>all(8,e).map(D=>[D.map(r=>r[0]).join("+"),assess(D)]));})())
```
