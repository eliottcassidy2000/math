# Exact free phase capacities on eight and nine children

Following the seven-child affine comparison bank, keep the same one-reference-per-pair model: each hidden phase occupies an edge mask and has a common prime ancestor available as its physical reference. Different phase masks are disjoint. An order collision is equivalent to a nonempty mask union being a permutation graph (a difference of two orders).

**Capacity is four at eight children and six at nine.** Any valid bank with k phases needs at least 5k marked edges, since a graph with at most four edges is always a difference of two orders. It needs at least five unmarked edges as well: otherwise the complement of the union would be a difference of two orders, and reversing one order shows that so would the union. The at-most-four claim reduces to connected graphs on at most five vertices and was exactly checked in the preceding seven-child bank. This gives floor((binom(n,2)−5)/5), which is 4 for n=8 and 6 for n=9.

Here are matching banks, written as cyclic sequences of edges:

- Eight: 01234, 02715, 03547, 13756.
- Nine: 01234, 05476, 02487, 25637, 03518, 16857.

To certify a union G, impose on every induced two-edge path the necessary XOR constraint that its arrows both enter or both exit the center. A difference of two orders would satisfy the entire system. An inconsistent system on either G or its complement proves it is not a difference of two orders. Every one of the 15 and 63 unions below is certified by this little parity test; no enumeration of total orders is needed. The edge-disjointness checker is included.

**Affine amplification.** On m=9^d children, put this nine-child bank on every line of F_9^d. Every pair lies on one line. With sufficient ancestor phases of the same linear node, their six bits per 36 pairs are decoded independently line by line. The free phase capacity of this explicit construction is m(m−1)/12, up from m(m−1)/14 for the seven-child bank. This is a finite exact improvement with uniform algebraic placement, not a claim to beat the asymptotic pentagon packing.


```js
const banks=[[[0,1,2,3,4],[0,2,7,1,5],[0,3,5,4,7],[1,3,7,5,6]],[[0,1,2,3,4],[0,5,4,7,6],[0,2,4,8,7],[2,5,6,3,7],[0,3,5,1,8],[1,6,8,5,7]]];
for(const C of banks){
 const n=Math.max(...C.flat())+1, E=[],ix=Array.from({length:n},()=>[]);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){ix[i][j]=ix[j][i]=E.length;E.push([i,j]);}
 const L=E.length;
 const P=[];for(let v=0;v<n;v++)for(let u=0;u<n;u++)for(let w=u+1;w<n;w++)if(v!==u&&v!==w)
  P.push([ix[v][u],ix[v][w],ix[u][w],(v>u)^(v>w)]);
 const M=C.map(c=>c.reduce((s,a,i)=>s|(1n<<BigInt(ix[a][c[(i+1)%5]])),0n));
 let union=0n;for(const g of M){if(g&union)throw Error('overlapping masks');union|=g;}
 function bad(g,cp){
  const G=E.map((_,i)=>Number(g>>BigInt(i)&1n)^cp),A=E.map(()=>[]);
  for(const [a,b,c,s] of P)if(G[a]&&G[b]&&!G[c]){A[a].push([b,s]);A[b].push([a,s]);}
  const x=E.map(()=>-1);
  for(let a=0;a<L;a++)if(x[a]<0){x[a]=0;const Q=[a];for(let i=0;i<Q.length;i++){
   const u=Q[i];for(const [v,s] of A[u]){
    const z=x[u]^s;if(x[v]<0){x[v]=z;Q.push(v);}else if(x[v]!==z)return true;
   }
  }}
  return false;
 }
 let direct=0,comp=0;
 for(let d=1;d<(1<<M.length);d++){
  const g=M.reduce((x,y,j)=>x^(d>>j&1?y:0n),0n);
  if(bad(g,0))direct++;else if(bad(g,1))comp++;else throw Error('uncertified '+d);
 }
 console.log({n,phaseBits:M.length,direct,complementOnly:comp});
}
```
