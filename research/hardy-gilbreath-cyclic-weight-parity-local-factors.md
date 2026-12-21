# Exact mod-2 cyclicity factors for leading crown label graphs

This computes the first local factor in [Weil's positive-density theorem](https://github.com/eliottcassidy2000/math/blob/f4da8612a9ec1e1417050d1e00813038fcc2242b/research/weil-gilbreath-cyclic-leading-optima-rank-one-weighted-cores.md), separately with odd and even total weight. Each binary edge mask is one parity class of integer weights. Cyclicity requires grounded-Laplacian corank at most one mod 2; nonsingularity mod 2 is stricter. Among the seven-label graphs the pentagonal bipyramid is the known planar benchmark; the two nonplanar graphs only optimize the [label-tree relaxation](https://github.com/eliottcassidy2000/math/blob/32966bbfd030c31f1eda4f050486570f72bc15be/research/riemann-gilbreath-seven-label-exact-tree-relaxation.md).

| Grounded label graph | edges E | cyclicity passes | odd-total passes | even-total passes | nonsingular mod 2 |
|---|---:|---:|---:|---:|---:|
| K4 | 6 | 56 | 26 | 30 | 28 |
| K5-e | 9 | 420 | 216 | 204 | 208 |
| octahedron | 12 | 3316 | 1552 | 1764 | 1584 |
| pentagonal | 15 | 25360 | 13088 | 12272 | 11776 |
| K331 | 15 | 25208 | 13252 | 11956 | 11776 |
| I3+P4 | 15 | 25408 | 13352 | 12056 | 11936 |

The unrestricted denominator is 2^E; on either parity of the exact total it is 2^(E−1). The pentagonal benchmark passes 13,088/16,384 at odd total versus 12,272/16,384 at even total. The join I₃+P₄ has the best odd-total factor among the three seven-label hosts, but the **planar benchmark has the best even-total factor**. Two seven-label hosts have the same nonsingular count 11,776 but different cyclicity counts 25,360 and 25,208.

**Cut/cycle dictionary.** On the active odd-edge graph let B be vertex-by-edge incidence over F₂, c its number of connected components (including isolated vertices), and b the dimension of im Bᵀ ∩ ker B. These are the independent vectors which are both cuts and cycles. Since the Laplacian is BBᵀ, Bᵀ identifies its kernel modulo component-constant vectors with that intersection. Grounding subtracts exactly one dimension: constant vectors split the coordinate set to zero, and the omitted row is implied by the other rows. Thus grounded corank is c−1+b. The acceptable masks are connected with b≤1 or have two components with b=0. Among pentagonal masks, 7,795 connected cases pass with b=1 and 5,789 disconnected cases pass with c=2,b=0.

This is a single-prime factor, not a global density or optimum. It does not enforce signed physical cotree compatibility in the nonplanar relaxation or certify prime tapes.

## Exact replay

```js

function edges(a,b){const E=[];for(let i=0;i<a;i++)for(let j=0;j<b;j++)E.push([i,a+j]);return E;}
function bipyr(n){return [...Array.from({length:n},(_,i)=>[i,(i+1)%n]),...Array.from({length:n},(_,i)=>[i,n]),...Array.from({length:n},(_,i)=>[i,n+1])];}
const K4=Array.from({length:4},(_,i)=>Array.from({length:i},(_,j)=>[i,j])).flat(),K5m=Array.from({length:5},(_,i)=>Array.from({length:i},(_,j)=>[i,j])).flat().filter(([i,j])=>i!==4||j!==3);
const graphs=[["K4",4,K4],["K5-e",5,K5m],["octahedron",6,bipyr(4)],["pentagonal",7,bipyr(5)],["K331",7,[...edges(3,3),...Array.from({length:6},(_,i)=>[i,6])]],["I3+P4",7,[...edges(3,4),[3,4],[4,5],[5,6]]]];
function calc(n,E){
 const N=E.length,summary={},by={},sum=[0,0],odd=[0,0],even=[0,0];
 for(let a=0;a<1<<N;a++){
  const A=new Uint8Array(n-1),D=Array.from({length:n},(_,i)=>i);const find=i=>D[i]===i?i:D[i]=find(D[i]);
  let size=0;
  for(let j=0;j<N;j++)if((a>>j)&1){
    const [u,v]=E[j];size++;D[find(u)]=find(v);let z=(u<n-1?1<<u:0)^(v<n-1?1<<v:0);
    if(u<n-1)A[u]^=z;if(v<n-1)A[v]^=z;
  }
  let r=0;for(let j=0;j<n-1;j++){let i=A.findIndex((x,i)=>i>=r&&(x>>j&1));if(i<0)continue;[A[i],A[r]]=[A[r],A[i]];for(let i=r+1;i<n-1;i++)if(A[i]>>j&1)A[i]^=A[r];r++;}
  const c=D.filter((_,i)=>find(i)===i).length,k=n-1-r,b=k-c+1;
  const lab=c+","+b;summary[lab]=(summary[lab]||0)+1;
  if(k<=1){sum[0]++;(size%2?odd:even)[0]++;if(k===0){sum[1]++;(size%2?odd:even)[1]++;}}
  (by[size]??=[0,0])[0]+=+(k<=1);by[size][1]+=+(k===0);
 }
 return {summary,sum,odd,even,by};
}

const a=graphs.map(([s,n,E])=>{const R=calc(n,E);return [s,R.sum[0],R.odd[0],R.even[0],R.sum[1]]});
if(JSON.stringify(a)!=="[[\"K4\",56,26,30,28],[\"K5-e\",420,216,204,208],[\"octahedron\",3316,1552,1764,1584],[\"pentagonal\",25360,13088,12272,11776],[\"K331\",25208,13252,11956,11776],[\"I3+P4\",25408,13352,12056,11936]]")throw Error("parity census");
```
