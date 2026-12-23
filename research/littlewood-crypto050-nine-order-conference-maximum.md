# 050: Exact n=9 maximum conference tetrahedra, with five extremal switch classes

Scope: [000050-key-agreement-from-composable-keys](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000050-key-agreement-from-composable-keys) is cryptographic; manifest only inspected. Independent finite tournament enumeration closing the bracket in [049](https://github.com/eliottcassidy2000/math/commit/e8a33a73ac8daf6edffec6fa250ffcb67b96d27f).

The exact maximum K(9) of induced skew-conference four-subsets is 42, not 43 or44. There are exactly 25 rooted switch-class types attaining it, merging to FIVE unlabeled unrooted switching classes: three self-converse and one converse pair. Minimum cut-switch cyclic-triangle variance is therefore 21/4, agreeing with the Paley11 deletion construction but not unique.

## Exhaustive proof
Switch at any chosen root to make it a universal source. All remaining tournaments on eight vertices are possible. Rooted-switch isomorphism is precisely ordinary isomorphism of the eight other vertices: a switch preserving the source root is necessarily trivial. Generate their unlabeled representatives by extending each unlabeled tournament on n-1 vertices with every 2^(n-1) orientation of the new vertex; canonically minimize the edge-mask under all orders sorted by outdegree. Degree is an invariant, so this enumerates all permutations that matter and yields a complete isomorphism key. The counts for n=1,...,8 are 1, 1, 2, 4, 12, 56, 456, 6880. For each root-extended tournament compute K by the Pfaffian formula from 049, then merge the extremizers by re-rooting at each of their 9 vertices, canonically making each root a source and taking the minimum eight-vertex key. Converse is complementing the eight-vertex edge mask, with the root switched back to a source.

Exact rooted-type histogram K: {"0":1,"6":7,"10":9,"12":19,"14":9,"16":48,"18":76,"20":91,"22":154,"24":346,"26":416,"28":673,"30":1039,"32":1103,"34":1256,"36":987,"38":477,"40":144,"42":25}.
The maximum keys and their Gram absolute-value fingerprints are:

| min root key | rooted types | |Gram| histogram | converse key |
|---:|---:|---|---:|
| 600626 | 3 | {"1":35,"7":1} | 600626 |
| 1193058 | 5 | {"1":32,"3":3,"5":1} | 8541282 |
| 8541282 | 5 | {"1":32,"3":3,"5":1} | 1193058 |
| 8795234 | 9 | {"1":30,"3":6} | 8795234 |
| 10893457 | 3 | {"1":30,"3":6} | 10893457 |

The last two classes both have six magnitude-three entries and no larger marks; nevertheless they have nine and three rooted types respectively. The Paley deletion type has Gram defect graph K3 plus three K2 components and corresponds to key10893457; the other six-edge defect is a five-vertex five-edge component plus K2 and isolates. The class at key600626 instead bundles all the variance budget into one magnitude-seven Gram entry. Thus variance is not enough to read the named Gram geometry or the symmetry class.

## Reproduction (plain JavaScript)
```js
function canon(rows,n){
 let groups=new Map();
 for(let i=0;i<n;i++){let d=0,x=rows[i];while(x){x&=x-1;d++}
 if(!groups.has(d))groups.set(d,[]);groups.get(d).push(i)}
 let gs=[...groups.entries()].sort((a,b)=>a[0]-b[0]).map(x=>x[1]),best=Infinity,order=[];
 function recg(gi){
  if(gi===gs.length){let m=0,b=1;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
   if(rows[order[i]]>>order[j]&1)m+=b;b*=2}best=Math.min(best,m);return}
  let g=gs[gi];function rp(k){if(k===g.length){recg(gi+1);return}
   for(let j=k;j<g.length;j++){[g[k],g[j]]=[g[j],g[k]];order.push(g[k]);rp(k+1);order.pop();[g[k],g[j]]=[g[j],g[k]]}}
  rp(0)}
 recg(0);return best}
function decode(m,n){let a=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
 if(m%2)a[i]|=1<<j;else a[j]|=1<<i;m=Math.floor(m/2)}return a}
let prev=[0];
for(let n=2;n<=8;n++){let set=new Set;
 for(let m of prev){let a=decode(m,n-1);for(let mask=0;mask<(1<<(n-1));mask++){
  let b=a.map((r,i)=>r|((mask>>i&1)<<(n-1)));b.push(((1<<(n-1))-1)^mask);set.add(canon(b,n))}}
 prev=[...set];console.log(n,prev.length)}
let hist={},best=-1,examples=[];
function sign(a,i,j){return (a[i]>>j&1)?1:-1}
for(let m of prev){let a=decode(m,8),K=0;
 for(let i=0;i<8;i++)for(let j=i+1;j<8;j++)for(let k=j+1;k<8;k++){
  let ij=sign(a,i,j),ik=sign(a,i,k),jk=sign(a,j,k);
  if(Math.abs(ij-ik+jk)===3)K++;
  for(let l=k+1;l<8;l++)if(Math.abs(ij*sign(a,k,l)-ik*sign(a,j,l)+sign(a,i,l)*jk)===3)K++}
 hist[K]=(hist[K]||0)+1;if(K>best){best=K;examples=[m]}else if(K===best)examples.push(m)}
let classes={};
for(let m of examples){let a=decode(m,8);
 let T=Array.from({length:9},(_,i)=>Array.from({length:9},(_,j)=>i===j?0:i===8?1:j===8?-1:(a[i]>>j&1)?1:-1));
 let roots=[];
 for(let r=0;r<9;r++){let v=Array.from({length:9},(_,i)=>i).filter(i=>i!==r);
  let rows=v.map(i=>v.reduce((mask,j,jj)=>mask|((i!==j&&T[r][i]*T[i][j]*T[r][j]>0?1:0)<<jj),0));
  roots.push(canon(rows,8))}
 let key=Math.min(...roots);if(!classes[key])classes[key]={rootTypes:0,roots:[...new Set(roots)]};classes[key].rootTypes++}
console.log(best,hist,classes);
```

## Dictionary
This is an actual five-class extremum with a 3 self / 1 converse-pair split, not a numerical analogy to five Platonic solids. It extends prior 1,1,1,5 metagraph fibres, Petersen/Moore degree-three geometry, and the 60/5 converse-class work. Peers' named Gram and cycle witnesses are the relevant observables. Exact finite n9 census, not a general proof of extremal two-graphs or Chan–Pak.
