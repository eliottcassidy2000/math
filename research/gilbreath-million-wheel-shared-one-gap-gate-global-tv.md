# The same late readout on two nearly disjoint Gilbreath wheels

[Euler's exact quarter](https://github.com/eliottcassidy2000/math/blob/dcd13b2f52e8903914b3ea0eff301b207297d2c1/research/euler-gilbreath-five-wheel-row145-exact-quarter.md) is a statement about the uniform law on compatible linked tapes, not about prime frequencies. Here is the same *named* local event on both [jointly optimal five-prime panels](https://github.com/eliottcassidy2000/math/blob/86f7bcc1ce68b6477cbfc89f81552ef1fb1811dd/research/gilbreath-million-prefix-sharp-row146-five-primes-optimal.md), together with an exact global comparison.

## Fixed local selector

Both panels have forced prefix positions immediately before raw half-gap 733585 and at 733589 (the right endpoint is excluded from the block). Between them the complete list of compatible projected paths, in lexicographic order, is:

| Half-gaps at indices 733585–733588 | Height at (144,733576) | Height at (145,733575) |
|---|---:|---:|
| 7,75,3,6 | 0 | 0 |
| 7,75,5,4 | 0 | 0 |
| 7,77,3,4 | 2 | 2 |
| 9,75,3,4 | 0 | 0 |

Every entry of the table holds for *every* completion outside the four-gap block. In both charts, this named defect is read by one question: **is raw half-gap 733586 equal to 77?** Zero raw queries cannot decide even this particular cell, and one suffices. The next row-145 cell, at 733576, is identically 1 in both charts. Each block alternative has equal weight under the uniform law on full compatible tapes, because the external gluing factors cancel. Thus the local event has exact probability 1/4 on each panel. The full fold below shows this is the entire row-145 obstruction on both.

To reproduce the table, take the union of backward cones of (144,733576), (145,733575), and (145,733576). In the linked path graph, factor at every forced layer, enumerate the paths of each block touching those cones (including its full endpoints), and assign one variable per block. Apply the same reduced decision-diagram absolute-difference recursion as the row-146 verifier. Both nonconstant cells reduce to the same node with branches (0,0,2,0) and the table's named variable; the last comparison is constant 1. No independence of overlapping cones is assumed.

## Full late deadline law

The full replay on each panel finds exactly the same nonbinary-capable indices. At each named index, the localized replay computes the entire four-value vector in the path order above:

```
140 733566 [733585-733589: 0 0 0 2]
140 733570 [733585-733589: 0 0 0 2]
140 733574 [733585-733589: 0 0 2 0]
140 733578 [733585-733589: 1 1 3 1]
140 733582 [733585-733589: 1 1 3 1]
140 733586 [733585-733589: 0 0 2 0]
141 733565 [733585-733589: 0 0 0 2]
141 733574 [733585-733589: 0 0 2 0]
141 733577 [733585-733589: 0 0 2 0]
141 733578 [733585-733589: 1 1 3 1]
141 733581 [733585-733589: 1 1 3 1]
141 733582 [733585-733589: 1 1 3 1]
141 733586 [733585-733589: 0 0 2 0]
142 733564 [733585-733589: 0 0 0 2]
142 733574 [733585-733589: 0 0 2 0]
142 733578 [733585-733589: 1 1 3 1]
142 733580 [733585-733589: 1 1 3 1]
142 733582 [733585-733589: 1 1 3 1]
143 733577 [733585-733589: 0 0 2 0]
143 733578 [733585-733589: 1 1 3 1]
143 733579 [733585-733589: 1 1 3 1]
143 733580 [733585-733589: 1 1 3 1]
143 733581 [733585-733589: 1 1 3 1]
143 733582 [733585-733589: 0 0 2 0]
144 733576 [733585-733589: 0 0 2 0]
145 733575 [733585-733589: 0 0 2 0]
```

Consequently, on **both** wheels the fourth path first resets at row 143 and the third first resets at 146. The first two paths have already reset by 140. Hence the whole late deadline law is 1/2 by 140, 1/4 first at 143, and 1/4 first at 146, with no other late times. In particular individual hot cells at row 140 each have mass 1/4 but their union has mass **1/2**. This is why the single-cell marginals cannot determine the reset law without their shared labels. The decisive reads are raw half-gap 733585 (9 flags row 143) and raw half-gap 733586 (77 flags row 146). One raw read cannot distinguish all three outcomes because every individual supplied band offers at most two values; two suffice.

For the full replay add the following before `if(m<2)return 0;` in the existing C++ verifier (run both sets of primes through depth 146):

```cpp
if(t>=140){
 function<void(int)> show=[&](int x){
  if(x<256){cout<<" "<<x;return;}
  const auto& z=g.nodes[x];const auto& b=blocks[z.var];
  cout<<" ["<<b.l<<"-"<<b.h<<":";
  for(int y:z.ch)show(y);
  cout<<"]";
 };
 for(int j=0;j<l;j++)if(g.nodes[a[j]].maxheight>1){cout<<t<<" "<<j;show(a[j]);cout<<endl;}
}
```

## Global tape laws far apart

Let A and B be the compatible tape sets for the panels using 43 and 131 respectively. Their intersection is precisely the compatible set of the union of the two wheels. The exact integer count comparison gives

- 2^4088 < |B|/|A| < 2^4089.
- 2^1908 < |A|/|A ∩ B| < 2^1909.
- 2^5996 < |B|/|A ∩ B| < 2^5997.

In particular the total variation distance between the uniform laws on the two tape sets is (1-|A ∩ B|/|B|), strictly greater than (1-2^{-5996}), although both laws give the same quarter to the named cell defect. The laws on the two table outputs agree exactly. Neither global entropy nor inter-chart agreement of tape identities is needed to transport this local readout.

The following independently reproduces the global path counts as factorizations. At a singleton layer each incoming history has the same collection of possible suffixes, so the overall cardinality is the product of its segment counts. The logarithmic exponents above are established by comparisons of shifted BigInts, not by rounded logarithms.

```js
()=>{
const N=1048576, P=[],comp=new Uint8Array(16300000);
for(let i=2;i<comp.length&&P.length<N+2;i++)if(!comp[i]){P.push(i);if(i*i<comp.length)for(let j=i*i;j<comp.length;j+=i)comp[j]=1;}
const low=new Uint8Array(N), high=new Uint8Array(N);const pos=new Int32Array(N+1);pos[0]=3;
for(let i=0;i<N;i++){const x=(P[i+2]-P[i+1])/2;low[i]=x<3?x:3+4*Math.floor((x-3)/4)+((x-3)&1); high[i]=x<3?x:low[i]+2;pos[i+1]=pos[i]+2*low[i];}
function go(q){
const test=[3,5,13,193,...(q===0?[43,131]:[q])], marked=new Uint8Array(P.at(-1)+5*N);for(const p of test)for(let j=2*p;j<marked.length;j+=p)marked[j]=1;
const L=[[0]];for(let i=0;i<N;i++){let a=[];for(const k of L[i]){if(a.at(-1)!==k&&!marked[pos[i+1]+4*k])a.push(k);if(low[i]!==high[i]&&!marked[pos[i+1]+4*(k+1)])a.push(k+1);}L.push(a);}
for(let i=N-1;i>=0;i--)L[i]=L[i].filter(k=>L[i+1].includes(k)||(low[i]!==high[i]&&L[i+1].includes(k+1)));
let ctr={},bounds=[];for(let j=0,i=1;i<=N;i++)if(L[i].length===1||i===N){if(i-j>1||L[i].length!==1){let a=new Map([[L[j][0],1n]]);for(let k=j;k<i;k++){const b=new Map();for(const [u,n] of a){if(L[k+1].includes(u))b.set(u,(b.get(u)??0n)+n);if(low[k]!==high[k]&&L[k+1].includes(u+1))b.set(u+1,(b.get(u+1)??0n)+n);}a=b;}const count=[...a.values()].reduce((u,v)=>u+v,0n);ctr[count]=(ctr[count]??0)+1;if(j<733650&&i>733545&&count>1n)bounds.push([j,i,Number(count)]);}j=i;}
return {q,ctr,bounds,end:L[N],live:L.reduce((s,a)=>s+a.length,0),log2:Object.entries(ctr).reduce((a,[b,c])=>a+Math.log2(+b)*c,0)};
}
const [A,B,I]=[go(43),go(131),go(0)].map(o=>Object.entries(o.ctr).reduce((a,[n,k])=>a*BigInt(n)**BigInt(k),1n));
function bracket(x,y){let k=x.toString(2).length-y.toString(2).length;while((y<<BigInt(k))>x)k--;if(!(y<<BigInt(k)<x && x<y<<BigInt(k+1))) throw Error("strict bracket");return [k,k+1];}
return [bracket(B,A),bracket(A,I),bracket(B,I)];
}
```

Wrap the function above in parentheses and invoke it. This is a finite linked-wheel result, not an infinite-prime statement.
