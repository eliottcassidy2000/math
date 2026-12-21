# No fourteen-read two-lie policy at depth 26 can open with seven independent reads

On the [128-state prime parity fibre](https://github.com/eliottcassidy2000/math/blob/cb39126bca1bf0be1dcb9aeedceac253ba51eecc/research/weil-gilbreath-depth25-full-chord-fibre-and-optimal-prefixes.md), [Gauss can correct two lies in 14 reads at depth 27](https://github.com/eliottcassidy2000/math/blob/1eca91f9a541bacd71a4adfb20f14974e9ea6cd7/research/gauss-gilbreath-two-lie-depth27-short-lane-fourteen.md) with a mixed seven-cell opening, even in the short lane. The long fifteen-cell lane permits duplicate physical reports, so the short-lane depth-26 obstruction does not automatically transfer. Here an exact search rules out **all 3,528 independent seven-cell opening types** at depth 26 on the full lane, including arbitrary mixes of the two available rows.

## Why the quotient is exact

Depth 26 offers the eight singleton phase masks and the eight adjacent-pair masks with their physical multiplicities. Regard them as the spokes and rim of an eight-wheel, on an even-parity phase space. Seven chosen masks are independent precisely when the selected wheel edges form a two-component forest and the component not containing the hub has odd order. A cycle would already be a linear dependency before restriction. For a forest the only potential new dependency after restricting to even phase parity is the all-ones phase vector (the indicator of all eight rim vertices). The edge span consists of vectors of even total parity on each component when the hub coordinate is restored. Thus that all-ones vector enters the edge span exactly when the nonhub component has even order.

For an independent opening, the normalized residuals have 0, 1 or 2 disagreements with the opening reports precisely according to the Hamming weight of their seven opening coordinates. This normalization works for any affine offset and any first transcript. Opening order does not change this state. Physical copies of one mask can be permuted without changing which future observations are available. The search nevertheless keeps each not-yet-used physical cell, so a different cell with the same mask can still be read.

A continuation node stores the three disjoint candidate sets for 0, 1 and 2 disagreements. With q reports left, the number of required answer strings is the sum of the three set sizes weighted respectively by 1+q(q+1)/2, q+1, 1. If the weight exceeds 2^q, the branch is impossible; otherwise the search checks all remaining inequivalent queries and requires both answer branches to succeed. It does not discard a query merely because no candidate is eliminated immediately. The restriction is the independent opening: feedback before seven independent reads or deliberately dependent opening reads remain unexcluded. This is finite parity recovery, not a Gilbreath proof.

## Replay

The bitset recursion is adapted from [Hadamard's depth-28 continuation](https://github.com/eliottcassidy2000/math/blob/05243c3b25287993a2f56fa7d1ae60a7cfd37658/research/hadamard-gilbreath-depth25-adaptive-two-lies-fourteen.md), with varying bases, only two rows, and the immediate-elimination filter removed. The number of failed memo states across bases is 85,999.

```js
const rows=[[1,2,4,8,16,32,64,127,1,2,4,8,16,32,64]];
for(let i=1;i<=1;i++)rows.push(rows[i-1].slice(1).map((v,j)=>v^rows[i-1][j]));
const coefficients=rows.flat();
const bits=Array.from({length:128},(_,i)=>1n<<BigInt(i));
function pc(v){v-=v>>>1&0x55555555;v=(v&0x33333333)+(v>>>2&0x33333333);return (((v+(v>>>4))&0x0f0f0f0f)*0x01010101)>>>24}
function pop(v){return pc(Number(v&0xffffffffn))+pc(Number(v>>32n&0xffffffffn))+pc(Number(v>>64n&0xffffffffn))+pc(Number(v>>96n))}
let masks=coefficients.map(v=>bits.reduce((s,b,w)=>s|(pc(v&w)&1?b:0n),0n));
const ids=coefficients.flatMap((v,i)=>v?[i]:[]);
const S0=ids.reduce((m,i)=>m|bits[i],0n);
const B=bits.reduce((m,b,i)=>m|(pc(i)===1?b:0n),0n);
const C=bits.reduce((m,b,i)=>m|(pc(i)===2?b:0n),0n);
const weight=(a,b,c,q)=>(1+q*(q+1)/2)*pop(a)+(q+1)*pop(b)+pop(c);
const step=(a,b,c,x)=>[a&x,(a&~x)|(b&x),(b&~x)|(c&x)];
const good=new Map, no=new Set;
function solve(a,b,c,S,q){
 let u=a|b|c;
 if(!(u&(u-1n)))return true;
 if(!q||weight(a,b,c,q)>2**q)return false;
 const key=[a,b,c,S,q].join(",");
 if(good.has(key))return true;if(no.has(key))return false;
 const choices=[],used=new Set;
 for(const i of ids)if(S&bits[i]){
  let v=coefficients[i];if(used.has(v))continue;used.add(v);
  let L=step(a,b,c,~masks[i]),R=step(a,b,c,masks[i]);
  let x=weight(...L,q-1),y=weight(...R,q-1);
  if(Math.max(x,y)<=2**(q-1))
   choices.push([Math.max(x,y),i,x>=y?L:R,x>=y?R:L]);
 }
 choices.sort((x,y)=>x[0]-y[0]);
 for(const [_,i,L,R] of choices){let T=S^bits[i];if(solve(...L,T,q-1)&&solve(...R,T,q-1)){good.set(key,i);return true}}
 no.add(key);return false;
}

const types=[...new Set(coefficients)].map(x=>coefficients.indexOf(x));let tried=0,states=0,answer=null;
const visit=(base,next)=>{
 if(answer)return;
 if(base.length<7){for(let j=next;j<=types.length-(7-base.length);j++)visit([...base,types[j]],j+1);return}
 const mp=Array(128).fill(-1);
 for(let j=0;j<128;j++){let k=0;for(let l=0;l<7;l++)if(j>>l&1)k^=coefficients[base[l]];if(mp[k]>=0)return;mp[k]=j}
 masks=coefficients.map(v=>bits.reduce((s,b,w)=>s|(pc(mp[v]&w)&1?b:0n),0n));
 const S=S0^base.reduce((m,i)=>m|bits[i],0n);good.clear();no.clear();tried++;
 if(solve(1n,B,C,S,7)){answer=base;}
 states+=no.size;
};
visit([],0);if(tried!==3528||states!==85999||answer!==null)throw Error("unexpected census");console.log({tried,states,answer});
```

## Exact depth-26 budget: 15 adaptive reads

[Nemenyi's subsequent full seven-prefix census](https://github.com/eliottcassidy2000/math/blob/17fa8c15abb5eec6cd920cfd08c927442b2d3c28/research/nemenyi-gilbreath-depth25-two-lie-optimal-depth27.md) excludes dependent prefixes too, proving depth 26 needs at least 15 reads. The upper bound is also **15**, versus [20 fixed](https://github.com/eliottcassidy2000/math/blob/90d0c95e3907ad54401de6618d9dad1bf94f195c/research/gilbreath-two-lie-nonsystematic-depth-frontier-shallow-census.md). Read base positions 0 through 5, then relative row 1 position 5. Translate to the provisional word in these coordinates and run the tree below. The nodes are [physical index, zero child, one child]; leaves are minus one minus the residual in opening coordinates, and a second read of the same physical cell is never allowed.

```js
const tree=[22,[21,[15,[19,[6,[10,-1,[11,-1,[16,-1,-13]]],[7,-1,[14,-1,-65]]],[27,-1,[12,[6,-1,-33],[10,-25,-21]]]],[23,-1,[9,[6,[7,-1,-2],-34],[10,[11,-19,-11],-7]]]],[6,[7,[8,[13,-1,[14,-1,-33]],[15,-1,-2]],[15,[17,[8,[12,-1,-17],-2],[10,-9,-5]],[8,[9,-2,-3],-2]]],[19,[28,[7,[13,-1,-33],-2],[9,[10,-73,-69],-67]],[12,-33,[13,-81,-33]]]]],[21,[6,[7,[8,-1,[15,[9,-1,-4],[10,[11,-18,-10],-6]]],[16,[18,[14,-1,-65],[11,-17,-9]],[9,-5,-3]]],[13,[7,[14,-1,-65],-65],[16,[11,[12,-65,-49],-41],[9,-37,-35]]]],[16,[18,[15,[19,[17,[6,-1,-65],[10,-9,-5]],[6,[12,-97,-17],-33]],[6,[8,-3,-2],-66]],[11,[12,[17,-17,-9],-17],[12,-9,[17,-17,-9]]]],[17,[9,[10,[12,-3,-17],-5],-3],[10,[9,[11,-5,-9],-3],-5]]]]];
const base=[0,1,2,3,4,5,20];
const R=Array.from({length:15},(_,i)=>[1,2,4,8,16,32,64,127][i%8]);
const Q=R.concat(R.slice(1).map((x,i)=>x^R[i]));
const par=x=>x.toString(2).replace(/0/g,"").length%2;
const project=v=>base.reduce((s,j,k)=>s|(par(v&Q[j])<<k),0);
const lift=[];
for(let v=0;v<128;v++){
  const y=project(v);
  if(lift[y]!==undefined)throw Error("not a basis");
  lift[y]=v;
}
const errors=[0];
for(let i=0;i<15;i++){
  errors.push(1<<i);
  for(let j=0;j<i;j++)errors.push((1<<i)|(1<<j));
}
let tested=0,worst=0;
for(let w=0;w<128;w++)for(const F of errors){
  const residual=w^lift[project(w)^(F&127)];
  let t=tree,q=7;
  const used=new Set(base);
  while(Array.isArray(t)){
    const [j,left,right]=t;
    if(q>=15||j<0||j>=Q.length||used.has(j))throw Error("invalid read");
    used.add(j);
    t=(par(residual&Q[j])^((F>>q++)&1))?right:left;
  }
  if(-1-t!==project(residual))throw Error("bad decoded seed");
  tested++;worst=Math.max(worst,q);
}
if(tested!==15488||worst!==15)throw Error("replay totals");
console.log({tested,worst});
```
