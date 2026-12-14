# The required quartic truth table is exactly two received words from cubic

On the [eight optimal six-tap layouts](https://github.com/eliottcassidy2000/math/blob/e7cec8d9538b7a35f70be660410a063a4b8c2571/research/gilbreath_cap14_blind_wrong_bit_quartic_optimum_20261214.md) the signed graph of radius-one read requirements has one nontrivial connected component, on exactly **47 of 64** received words. Its coloring is forced up to global complement. On each layout and each fixed polarity, the exact Hamming distance from this required partial truth table to a cubic is **two**, attained by exactly **four pairs of edited received words**. There are exactly eight cubic polynomials per nearest edited truth table, or 32 per polarity. This is a truth-table distance, not the number of conflicting source pairs or a claim of correctness after an edit.

On T=(30,32,36,136,138,140), with mask order low-to-high and the required color at zero set to zero, the four possible edits are
```
{34,42}, {39,47}, {51,55}, {54,55}.
```
For the first edit one cubic is the XOR of monomials with masks
```
2,3,6,8,9,10,12,13,18,21,24,32,33,34,36,40,48,50.
```
One quartic term [also suffices](https://github.com/eliottcassidy2000/math/blob/2b5ebcd46eefd8036e611b6cbd3934b31db08846/research/gilbreath_cap14_quartic_leading_term_product_code_20261214.md) to make an exact unedited checksum. This offers a different cost measure for the same obstruction.

**Syndrome proof.** Restrict RM(3,6) to the required 47 words, getting a rank-39 code. Reduce each unit vector and the required color column modulo this code. A single edited value can work exactly when the target syndrome is one unit-vector syndrome; it is never one. The exactly four unordered pairs of unit-vector syndromes summing to the target give the optimum. Rank 39 also shows that each achievable table on the 47 words has 2^(42−39)=8 cubic extensions. This is the quotient counterpart of the [dual affine four-flat witness family](https://github.com/eliottcassidy2000/abstract-structures/blob/8161dbbee8913c08d8661269986d1d84fa58678a/abstract-concepts/gilbreath-quartic-obstruction-affine-four-flat-dual.md).

## Replay
Use the chart data Y,C and signed-graph test from the [base verifier](https://github.com/eliottcassidy2000/math/blob/8520ccfd19c3f852b03d8b84a28dfb4078cc22bc/research/gilbreath_cap14_blind_bit_and_register_corruption_20261214.md).

```js
const tri=L=>L.flatMap((a,i)=>L.slice(i+1).flatMap((b,j)=>L.slice(i+j+2).map(c=>[a,b,c])));
const pop=x=>{let k=0;for(;x;x&=x-1)k++;return k;};
const mon=Array.from({length:64},(_,i)=>i).filter(x=>pop(x)<=3);
let layouts=0;
for(const a of tri(C[0]))for(const b of tri(C[1])){
 const T=a.concat(b).sort((x,y)=>x-y);if(!test(Y,T,1,'bit'))continue;
 layouts++;
 const X=Y.map(r=>T.reduce((s,p,j)=>s|(r[p]<<j),0));
 const ed=Array.from({length:64},()=>[]);
 function join(i,j,z){ed[i].push([j,z]);ed[j].push([i,z]);}
 for(let i=0;i<X.length;i++){
  join(X[i],X[i^1],1);for(let k=0;k<6;k++)join(X[i],X[i]^(1<<k),0);
 }
 const color=ed.map(()=>-1),G=[ed.findIndex(v=>v.length)];color[G[0]]=0;
 for(const u of G)for(const [v,z] of ed[u]){
  if(color[v]<0){color[v]=color[u]^z;G.push(v);}else A(color[v]===(color[u]^z));
 }
 G.sort((a,b)=>a-b);A(G.length===47&&ed.filter(v=>v.length).length===47);
 const basis=new Map();
 const pack=f=>G.reduce((x,u,j)=>x|(f(u)?1n<<BigInt(j):0n),0n);
 for(const m of mon){let y=pack(u=>(u&m)===m);while(y){const l=y&-y;if(!basis.has(l)){basis.set(l,y);break;}y^=basis.get(l);}}
 function red(y){for(let j=0;j<G.length;j++){const l=1n<<BigInt(j);if((y&l)&&basis.has(l))y^=basis.get(l);}return y;}
 const S=G.map((_,j)=>red(1n<<BigInt(j))),target=red(pack(u=>color[u]));
 A(basis.size===39&&target!==0n&&!S.includes(target));
 const pairs=[];for(let i=0;i<G.length;i++)for(let j=i+1;j<G.length;j++)if((S[i]^S[j])===target)pairs.push([G[i],G[j]]);
 A(pairs.length===4);
 if(T.join()==='30,32,36,136,138,140')A(pairs.join(';')==='34,42;39,47;51,55;54,55');
}
A(layouts===8);
```

Changing two required output values is a diagnostic relaxation, not an operational way to repair the channel: an adversary is still allowed to produce either edited received word.
