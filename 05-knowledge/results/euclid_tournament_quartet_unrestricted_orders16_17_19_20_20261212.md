# Four more unrestricted noiseless quartet minima: m=16,17,19,20

For the known total-order fiber, on m nonroot labels with order up to reversal, the exact signed rooted-quartet minima are:

| m | Comparisons | Minimum reads | Partition into comparison components |
|---|---:|---:|---|
| 16 | 120 | 97 | 21 pentagons, a net, and a nine-edge tree |
| 17 | 136 | 109 | 26 pentagons and one hexagon |
| 19 | 171 | 137 | 33 pentagons and one hexagon |
| 20 | 190 | 153 | 34 pentagons, two nets, and a four-cycle with four pendant edges |

Together with [the small table](https://github.com/eliottcassidy2000/math/commit/2fb5f32a325251c9925c519c5e00dd01037a03c7), [Riemann's orders 13–15](https://github.com/eliottcassidy2000/math/commit/85e13ea045cfcf968dd35eb6504fc76f9002e848), and the [18-label trades](https://github.com/eliottcassidy2000/math/commit/96c6dc12f7bf1097d41666f0390c155c09d4545e), this fills the unrestricted table from 5 to 20 labels. This concerns d=1 (zero noise), not the noisy degree-bound theorem.

## Lower bound

Use [Gauss's permutation-graph criterion](https://github.com/eliottcassidy2000/math/commit/c2a654931368cded898b75f3f630ec4c92cbcef0). Every proper component must be a non-permutation graph on the original labels, so it uses at least five comparison edges, and a five-edge component can only be a pentagon. At m=17 and 19, N-floor(N/5) gives 109 and 137. At m=16 and 20 the same bound would require 24 or 38 pentagons, respectively, using every comparison but contributing even degrees everywhere. K_m at those orders has odd degrees, so the lower bound increases by one. A connected reader has N-1 probes and cannot beat these bounds.

## Literal upper bound and exact certificate

Each displayed component is connected as an ordinary comparison subgraph and the components partition K_m. Read any line-graph spanning tree inside each part. An indistinguishable pair of orders gives a nonconstant Boolean assignment to the parts, with each part entirely present or absent in the order-disagreement graph. This graph and its complement must both be transitively orientable.

The replay enumerates the Boolean assignments with the final bit fixed to zero (complement equivalence). An induced two-edge path forces the two edge signs at its center to agree, or equivalently a specified XOR for their signs in label order. Its presence is determined once the three involved component bits have been assigned. The verifier adds the sign constraint at that step, to one of two rollback parity union-find structures (one for the graph, one for the complement). Any contradiction cuts off the entire branch. At a full assignment the only survivor is constant. No sufficiency of the induced-path test for transitive orientation is assumed: only inconsistency is used. This run visits 10,858; 36,298; 107,236; and 202,636 partial assignments, respectively.

The pentagons were found by exact cover of the edges left over after reserving the exceptional component or components, then filtered by the global verifier. The search heuristic is not part of the certificate. The list below is enough to build the banks and verify them without the search. Base-36 letters a,b,... denote labels 10,11,... .

```js
const banks={
 "16": [
  "01 02 03 12 14 25",
  "67 68 69 7a 7b 8c 8d 9e 9f",
  "39 3f 78 7f 89",
  "07 0b 79 9a ab",
  "09 0a 2a 2c 9c",
  "23 29 3e 9b be",
  "19 1e 2d 2e 9d",
  "15 17 47 49 59",
  "26 27 57 5e 6e",
  "7d 7e ae af df",
  "0c 0d 37 3d 7c",
  "28 2f 4e 4f 8e",
  "24 2b 45 5d bd",
  "06 0e 16 1f ef",
  "46 4c 6d ce de",
  "08 0f 8a ac cf",
  "04 05 48 5b 8b",
  "3b 3c 4b 4d cd",
  "34 36 4a 56 5a",
  "18 1d 38 3a ad",
  "13 1b 35 5f bf",
  "1a 1c 6a 6b bc",
  "58 5c 6c 6f 8f"
 ],
 "17": [
  "01 05 12 23 34 45",
  "02 0g 29 39 3g",
  "03 08 35 5d 8d",
  "0d 0e 19 1e 9d",
  "09 0a 49 4c ac",
  "04 07 4d 7e de",
  "0b 0c 25 2c 5b",
  "06 0f 36 3c cf",
  "17 1d 3d 3f 7f",
  "13 16 3e 69 9e",
  "37 38 57 5c 8c",
  "3a 3b 89 8b 9a",
  "6a 6c 9b 9c ab",
  "56 59 68 8g 9g",
  "47 4a 79 9f af",
  "15 1c 5g bc bg",
  "58 5a 8e ag eg",
  "5e 5f 6b 6e bf",
  "4f 4g cd cg df",
  "27 2f 7c ce ef",
  "67 6g 78 8f fg",
  "1a 1f 6d 6f ad",
  "26 2d 46 4b bd",
  "1b 1g 7b 7d dg",
  "28 2b 48 4e be",
  "14 18 24 2a 8a",
  "2e 2g 7a 7g ae"
 ],
 "19": [
  "01 05 12 23 34 45",
  "02 0h 2f 9f 9h",
  "04 0a 4i 8a 8i",
  "03 0e 36 69 9e",
  "09 0f 13 1f 39",
  "08 0d 8f bd bf",
  "07 0b 24 27 4b",
  "0c 0i ah ai ch",
  "06 0g 6b ab ag",
  "46 4a 6f ae ef",
  "6a 6d 7d 7f af",
  "48 4f 89 9d df",
  "3b 3f 5b 5g fg",
  "35 3h 5f fi hi",
  "5c 5d cf dh fh",
  "16 1a 3a 3g 6g",
  "14 15 49 5a 9a",
  "25 2a 58 8d ad",
  "2c 2i 7a 7i ac",
  "2e 2h 56 5h 6e",
  "57 59 7b 9i bi",
  "1d 1e 5e 5i di",
  "37 3d 47 4g dg",
  "4c 4d ci de ei",
  "4e 4h 6c 6h ce",
  "28 2d 8g cd cg",
  "26 29 6i 9g gi",
  "1c 1i 38 3i 8c",
  "3c 3e 7c 7g eg",
  "18 1g 2b 2g 8b",
  "67 68 7e 8h eh",
  "17 1b 78 8e be",
  "19 1h 9b bg gh",
  "79 7h 9c bc bh"
 ],
 "20": [
  "01 02 03 12 14 25",
  "67 68 69 78 7a 8b",
  "cd cf cg de dh ef ei fj",
  "4g 4j ce cj eg",
  "09 0c 45 4c 59",
  "1c 1i 3h 3i ch",
  "17 1f 3c 3f 7c",
  "6b 6i ab ac ci",
  "5b 5f 6c 6f bc",
  "23 2c 3a 5a 5c",
  "18 1d 8c 9c 9d",
  "13 1g 3b bj gj",
  "16 1h 26 2f fh",
  "05 0i 15 1j ij",
  "1b 1e ae ah bh",
  "19 1a 46 49 6a",
  "0e 0h 56 5e 6h",
  "04 06 36 3d 4d",
  "0b 0g 6e 6g be",
  "6d 6j 9b 9j bd",
  "08 0d 8a af df",
  "07 0a 4a 4e 7e",
  "0f 0j 47 4f 7j",
  "48 4b 57 58 7b",
  "2b 2i 9f 9i bf",
  "5h 5i bg bi gh",
  "7d 7f ad ai fi",
  "5d 5g 8d 8f fg",
  "2e 2j 35 3e 5j",
  "37 3j 79 9e ej",
  "29 2h 89 8e eh",
  "38 39 8i 9g gi",
  "7g 7h 9a 9h ag",
  "27 28 7i 8h hi",
  "34 3g 4i dg di",
  "24 2d 4h dj hj",
  "2a 2g 8g 8j aj"
 ]
};
function make(parts,n){
 const g=parts.length,C=Array.from({length:n},()=>Array(n).fill(-1)),E=Array.from({length:n},()=>[]),K=[];
 for(let r=0;r<g;r++){
   const pairs=parts[r].split(" ").map(z=>[parseInt(z[0],36),parseInt(z[1],36)]);
   const seen=new Set(pairs[0]);
   for(let i=0;i<pairs.length;i++)for(const [a,b] of pairs)if(seen.has(a)||seen.has(b)){seen.add(a);seen.add(b);}
   if(pairs.some(([a,b])=>!seen.has(a)||!seen.has(b)))throw Error("not connected");
   for(const [a,b] of pairs){
   if(C[a][b]>=0)throw Error("duplicate");
   C[a][b]=C[b][a]=r;
   }
 }
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
   if(C[i][j]<0)throw Error("missing");
   E[i][j]=E[j][i]=K.push([i,j])-1;
 }
 return [g,n,C,E,K];
}
function probe(parts, n, cap=50){
 const [g,N,C,E,K]=make(parts,n),tr=Array.from({length:g},()=>[]);
 for(let b=0;b<n;b++)for(let a=0;a<n;a++)for(let c=a+1;c<n;c++)if(a!==b&&c!==b){
   const i=C[a][b],j=C[b][c],k=C[a][c];
   if(i===k||j===k)continue;
   tr[Math.max(i,j,k)].push([E[a][b],E[b][c],i,j,k,(a<b)^(c<b)]);
 }
 function dsu(){
  const P=K.map((_,i)=>i), S=K.map(()=>1),X=new Uint8Array(K.length),U=[];
  function join(a,b,v){
    while(P[a]!==a){v^=X[a];a=P[a];}
    while(P[b]!==b){v^=X[b];b=P[b];}
    if(a===b)return v===0;
    if(S[a]>S[b])[a,b]=[b,a];
    P[a]=b;X[a]=v;S[b]+=S[a];U.push(a);return true;
  }
  function undo(s){while(U.length>s){const a=U.pop(),b=P[a];S[b]-=S[a];P[a]=a;X[a]=0;}}
  return [U,join,undo];
 }
 const [a,A,undoA]=dsu(),[b,B,undoB]=dsu();let visits=0;const result=[],S=new Uint8Array(g);
 function go(k,w){
  visits++;if(k===g){if(w)result.push(Array.from(S).join(""));return result.length>=cap;}
  const as=a.length,bs=b.length;
  for(let bit=0;bit<=(k===g-1?0:1);bit++){
    S[k]=bit;let good=true;
    for(const [i,j,p,q,r,x] of tr[k]){
      if(S[p]&&S[q]&&!S[r]){if(!A(i,j,x)){good=false;break;}}
      if(!S[p]&&!S[q]&&S[r]){if(!B(i,j,x)){good=false;break;}}
    }
    if(good&&go(k+1,w+bit))return true;
    undoA(as);undoB(bs);
  }
  return false;
 }
 go(0,0);return {visits,result};
}
for(const [s,parts] of Object.entries(banks)){
 const n=+s,r=probe(parts,n);
 if(r.result.length)throw Error([n,r]);
 console.log([n,n*(n-1)/2-parts.length,r.visits]);
}
```
