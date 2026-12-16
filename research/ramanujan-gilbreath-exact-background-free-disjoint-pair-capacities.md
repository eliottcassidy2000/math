# Exact disjoint-pair limits without a background bank

For the synthetic width-eight prefix with letters (1,5), use only full third blocks. All individual alternatives must be admissible. Distinguish two problems:

* **Pair graph:** the only inadmissible pairs are disjoint, but larger sets may fail without containing an inadmissible pair.
* **Pure matching complex:** a set fails if and only if it contains a complete pair from the specified matching.

The sharp, background-free capacities are **16 pairs** in the graph and **10 pairs** in the pure complex. Thus an accurate graph can conceal spurious higher-order obstructions. The pure cutoff was also obtained independently in [the ten-pair replay](https://github.com/eliottcassidy2000/math/blob/95bcf99acfa38a6896192ac139ff7eeb956df3c5/research/gilbreath-no-background-exact-ten-disjoint-forbidden-pairs.md); the larger graph cutoff and its independent all-prime replay are the additional result here. These capacities do not assert anything about actual consecutive primes or solve Gilbreath's conjecture.

[The arbitrary-pattern background construction](https://github.com/eliottcassidy2000/math/blob/f7e035c8ef5fa1d9bad966edf6a0eb87d6cc244c/research/gilbreath-wheel-admissibility-arbitrary-hereditary-patterns.md) is not in conflict: it holds extra branches fixed. The [one-wheel identity minor](https://github.com/eliottcassidy2000/math/blob/7351dded0b59e6d9ee52d66cb04edce43663c31c/research/gilbreath-private-hole-identity-minors-and-arity-bounds.md) detects a single minimal obstruction, not a family of interlocking obstructions. The October [alphabet-three shield](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/gilbreath_alphabet_three_size_six_20261019.md) and [Chase's block-parentage Lemmas 3.2–3.3](https://link.springer.com/article/10.1007/s00208-023-02579-w#Sec3) are examples of bounds on actual absolute-difference iteration under additional data; pair-compatibility of alternative actual offset sets does not establish their hypotheses.

## Localization and why capacities add

A prefix has at most 17 distinct addresses; two full alternatives add at most 16. Thus a failed pair is witnessed at a prime at most 31. The shared parity and phase (even gaps, C≡K nonzero mod 3, full letters t≡2 mod 3) exclude 2 and 3. If K vanishes at another prime, all alternatives have identical residue traces there and no admissible singles can give a failed pair. Otherwise divide offsets by K, write c=C/K, and record the prefix P and its final seam z modulo p. A letter t adds precisely the eight addresses z+j(c+t), 1≤j≤8.

Assign each failed pair to one witnessing prime. At each prime the pairs assigned there are a local induced matching in the graph on individually admissible residue types. In the pure case all their transversals (one endpoint from each pair) must also pass that wheel. No two used vertices of an induced matching can be copies of the same residue type: partners would either have identical trace or create an extra cross-edge. For a quick extra bound in the pure case, each missing prefix residue can be missed by **at most one transversal**: every pair covers that residue, so at most one endpoint of each pair avoids it. Thus k disjoint pairs at a single wheel require at least 2^k holes in the prefix for the pure complex. This is the coverage analogue of retaining distinct named residue slots rather than only a rank.

| Prime | 5 | 7 | 11 | 13 | 17 | 19 | 23 | 29 | 31 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Pair graph | 0 | 0 | 1 | 2 | 7 | 4 | 2 | 0 | 0 |
| Pure complex | 0 | 0 | 1 | 2 | 3 | 2 | 2 | 0 | 0 |

The finite census below sweeps every ratio and every unordered selection of pair edges, pruning only crossing edges, shared endpoints and, in the pure case, a filled transversal. A partial bad transversal cannot be repaired by adding endpoints of new pairs. These local bounds add by assigning each pair once.

Conversely the bounds are simultaneously attainable. At a prime a letter t≡−c is **silent**: it adds only the seam, already in the prefix. Use the census's maximizing local matching at each of the five active primes, and give all other physical alternatives that silent letter at that prime. CRT makes the residues simultaneous, independently of the common even positive C,K chosen with 0<C<3K, C≡K≠0 mod 3. All actual letters may be chosen distinct with t≡2 mod 3 and C+tK>2(C+5K); also C+5K>2(C+K) and C+5K<8K. Multiply all gaps by the product of primes through the total number of addresses except 3 and the active primes. The extra wheels collapse, and the five local graphs or complexes paste without interference. This construction uses **no background**.

The compatible labellings across primes are analogous to the [crossed calibration chart construction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4b65c2ac6b943d9c96e36dc811cbffb1fcf99ebc/sources/project04-soft-crossed-calibration-matches-hard-optimum.md). The transferable move is CRT with a neutral local label; neither calibration distance nor parity-polynomial rank is an OR-cover test.

## Reproduction

The first part enumerates local capacities. The second independently builds integer addresses and checks all singleton and pair reports at every relevant prime; in the pure case it also checks all 1,024 maximal transversals. For primes beyond the address bound no subfamily can fill the wheel.

```js
const mod=(x,p)=>(x%p+p)%p;
function graph(p,c,pure){
 let z=0,H=1;
 for(let i=0;i<16;i++){z=mod(z+c+(i<8?(i%2?0:1):5),p);H|=1<<z;}
 const U=p===31?2147483647:(1<<p)-1;
 if(H===U)return [];
 const B=[];
 for(let t=0;t<p;t++){
  let S=H;for(let j=1;j<=8;j++)S|=1<<mod(z+j*(c+t),p);
  if(S!==U)B.push([t,S]);
 }
 let E=[];for(let i=0;i<B.length;i++)for(let j=i+1;j<B.length;j++)if((B[i][1]|B[j][1])===U)E.push([i,j]);
 const adj=(i,j)=>(B[i][1]|B[j][1])===U;
 const compat=([i,j],[k,l])=>i!==k&&i!==l&&j!==k&&j!==l&&!adj(i,k)&&!adj(i,l)&&!adj(j,k)&&!adj(j,l);
 const someFull=(T,j,S)=>S===U||(j<T.length&&T[j].some(i=>someFull(T,j+1,S|B[i][1])));
 let best=[];
 function go(R,A){if(R.length>best.length)best=R;
 for(let i=0;i<A.length&&R.length+A.length-i>best.length;i++){const T=[...R,A[i]];if(!pure||!someFull(T,0,H))go(T,A.slice(i+1).filter(e=>compat(A[i],e)));}}
 go([],E);return best.map(e=>e.map(i=>B[i][0]));
}

const PP=[5,7,11,13,17,19,23,29,31];
for (const [v,want] of [[false,[0,0,1,2,7,4,2,0,0]],[true,[0,0,1,2,3,2,2,0,0]]]){
  const row=PP.map(p=>Math.max(...Array.from({length:p},(_,c)=>graph(p,c,v).length)));
  if(row.join()!==want.join()) throw Error(row);
}
const Q=[11,13,17,19,23];
const graphRows=[[0,[[1,3]]],[8,[[0,10],[3,7]]],[8,[[0,1],[2,16],[3,15],[4,14],[6,12],[7,11],[8,10]]],[5,[[0,9],[2,12],[3,6],[13,15]]],[2,[[3,13],[5,20]]]];
const pure=[[0,[[1,3]]],[8,[[0,10],[3,7]]],[8,[[0,1],[7,11],[8,10]]],[0,[[1,6],[8,11]]],[2,[[3,13],[5,20]]]];
function replay(rows, strong){
 const md=(x,p)=>(x%p+p)%p;
 function crt(A){
   let x=0n,m=1n;for(let [p,a] of A){p=BigInt(p);a=BigInt(a);while(md(x,p)!==md(a,p))x+=m;m*=p;}return [x,m];
 }
 const [C,m]=crt([[2,0],[3,2],...Q.map((p,i)=>[p,2*rows[i][0]])]),K=m+2n;
 const pairs=rows.flatMap(([c,E],i)=>E.map(e=>[i,e]));
 const ts=pairs.flatMap(([i,e])=>e.map(t=>{let [x,M]=crt([[3,2],...Q.map((p,j)=>[p,j===i?t:-rows[j][0]])]);while(x<13n)x+=M;return x;}));
 if(new Set(ts).size!==ts.length)throw Error("repeat");
 const F=C+5n*K,P=[];
 for(let p=2;p<=17+8*ts.length;p++){let v=true;for(let d=2;d*d<=p;d++)if(p%d===0)v=false;if(v)P.push(p);}
 const D=P.filter(p=>p!==3&&!Q.includes(p)).reduce((a,p)=>a*BigInt(p),1n);
 for(let p of P){
  let z=0n,H=new Set([z]);p=BigInt(p);
  for(let j=0;j<16;j++){z=md(z+D*(j<8?(j%2?C:C+K):F),p);H.add(z);}
  const R=ts.map(t=>{if(!(C+t*K>2n*F))throw Error("height");return Array.from({length:8},(_,j)=>md(z+D*BigInt(j+1)*(C+t*K),p));});
  function full(I){return BigInt(new Set([...H,...I.flatMap(i=>R[i])]).size)===p;}
  if(R.some((_,i)=>full([i])))throw Error("single");
  for(let i=0;i<R.length;i++)for(let j=i+1;j<R.length;j++){
   const expected=(i%2===0&&j===i+1&&Q[pairs[i/2][0]]===Number(p));if(full([i,j])!==expected)throw Error([i,j,String(p)]);
  }
  if(strong)for(let b=0;b<2**pairs.length;b++)if(full(pairs.map((_,i)=>2*i+(b>>i&1))))throw Error("extra face");
 }
 return [pairs.length,String(C),String(K),String(D),ts.map(String)];
}

if(replay(graphRows, false)[0]!==16 || replay(pure,true)[0]!==10) throw Error("capacity");
```
