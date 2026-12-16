# Two-row differences in the degree-57 Moore grid: exact erasure tariff and odd-cycle floor

**Conditional on a Moore graph, not a proof of existence or nonexistence.** Once its marked row matchings are specified, any two distinguished rows have an exact contrast code. Erasing any e whole exterior rows for 0≤e≤26 leaves individual-read distance 108−2e, for every graph and every choice of the erasures. At 27 whole-row erasures the lower bound is the number of odd cycles of the direct row matching. That bound is sharp in the one-pair permutation decomposition; sharpness does not assert a full grid completion.

## Convert the two-step pencil to differences of one column word

Root at an edge and use the [archived 56-by-56 satellite grid and exact two-step pencil](https://github.com/eliottcassidy2000/math/commit/2542f88bd086b6bd642179191708468968a30f29). Write P for the direct permutation from row i to row j, and T_k for the permutation going from i through a third row k to j. At each column c, the 56 values c, P(c), T_k(c) are all distinct. Indeed the same-column destination already shares its column head, the direct destination is adjacent, and every other destination has exactly one common satellite. A two-step route never uses the endpoint rows as intermediaries.

Place a(c) on row i and −a(c) on row j, with values in any nontrivial abelian group. The exterior adjacency read at the site reached from c in row k is a(c)−a(T_k(c)). The horizontal address relabels the sites of row k, not the observed values. The code is compared modulo constant words. Its Hamming distance is the minimum number of nonzero reads, by translation.

As a directed multigraph the full family comprises every ordered pair of different labels except the 56 edges of P. Each retained difference is an edge measurement. A binary cut suffices to compute minimum distance: for any nonconstant word use one nonempty proper value class or its complement; every cut edge contributes a nonzero read. A two-value word realizes the cut count. Hence rank/uniqueness holds over every field and recovery of exact differences uses a spanning tree of the retained address graph, not inversion of a potentially singular quadratic Gram matrix.

## Exact distance before the half-cut

Let S be the smaller side of a cut and s=|S|≤28. All directed ordered pairs give 2s(56−s) crossing reads. P uses at most 2s of these; each of e erased permutations uses at most 2s as well. Thus the surviving count is at least 2s(55−s−e). For 0≤e≤26 this concave quadratic is minimized over 1≤s≤28 at s=1 (the endpoints tie when e=26): at the endpoints the values are 108−2e and 56(27−e). A singleton attains 108−2e exactly because P and every T_k are derangements, each contributing one outgoing and one incoming crossing.

Thus, for instance, losing 26 whole rows leaves distance 56, for every choice of those rows. Given the retained route maps, e block erasures followed by b erroneous scalar reports and z marked scalar erasures admit unique correction whenever 2b+z<108−2e, for 0≤e≤26. This is the standard exact unique-decoding inequality for minimum distance, not a claim about obtaining unknown route maps.

## The 27th missing row probes odd cycles

After 27 erased rows, any nonbalanced cut is still crossed at least 54 times: use 2s(28−s) for 1≤s≤27. For a balanced cut, every odd cycle of P contains at least one noncrossing edge, so P crosses at most 56−o(P), where o(P) counts its odd cycles. The remaining crossing count is therefore at least 2·28²−(56−o(P))−27·56=o(P). Here o(P)≤18 since P has no fixed points. In particular 27 retained exterior rows suffice for recovery whenever P has an odd cycle; with 28 rows there is always recovery. This conclusion only uses the single marked pencil.

The local bound cannot be raised using the direct permutation and the pencil partition alone. Alternate the two colors along each even cycle and along each odd cycle except at a single edge. The number of odd cycles is even, so choose opposite majority colors on half the odd cycles to balance the cut. Extend the crossing part of P to a full permutation Q which swaps colors: within each of the two directions the prescribed partial matching extends in the complete bipartite graph. Between the two colors, removing Q leaves a 27-regular bipartite directed choice (left copy of each label to right copy). Factor it into 27 permutations by repeated Hall matchings, and call those erased. The graph of all remaining directed edges other than I, P and the erased permutations is 27-regular and factors again. The surviving cut count is exactly o(P). The all-even case can therefore truly disconnect at 27 erasures in the local relaxation. The proof never assumes those pencils for different row pairs can coexist in a common grid.

## Dictionary and next check

The older [row-pair and rectangle constraints](https://github.com/eliottcassidy2000/math/commit/b9429419b82c3c458242b7decd25bbca548af5f8) concern the *different* 45-by-45 weight-90 grid. Here exact coverage on the full edge grid gives a stronger readout law. [The marked partition obstruction](https://github.com/eliottcassidy2000/abstract-structures/commit/bd18ebaa387475f4c6a3389e51af73432cbb36b8) warns why independent pencil witnesses do not glue; the [Latin trade incidence construction](https://github.com/eliottcassidy2000/math/commit/e544e75e14437ca372005e96222f800868780745) supplies the parallel translation between compatible differences and connected incidence. The next structural test is whether two adjacent pencils can both realize the 27-row equality while sharing their route factors and obeying the transposed column pencil. The degree-57 graph remains open; see [Mačaj–Širáň](https://doi.org/10.1016/j.laa.2009.07.018) for the classical structural problem and [Smith–Montemanni](https://www.mdpi.com/2227-7390/14/23/4318) for the distinct group-of-derangements exclusion.

## Replay

The JavaScript below factors the one-pair witness for 138 cycle types: all fixed-point-free types of even size 4 through 16 and degree-57 profiles (56), (3,53), (2,3^18), giving half-erasure distances 0, 2 and 18. It checks the singleton distance with every singleton and all earlier erasure counts on those factorizations. Replace the final text call with console.log when running under Node.

```js
function cyclePermutation(parts) {
  let a=0; const p=[];
  for(const l of parts){for(let j=0;j<l;j++) p.push(a+(j+1)%l);a+=l;}
  return p;
}
function decompose(B,k){
  const n=B.length, out=[];
  for(let t=0;t<k;t++){
    const back=Array(n).fill(-1);
    function add(i, seen) {
      for(let j=0;j<n;j++) if(B[i][j]&&!seen[j]){
        seen[j]=1;
        if(back[j]<0||add(back[j],seen)){back[j]=i;return true;}
      }
      return false;
    }
    for(let i=0;i<n;i++) if(!add(i,Array(n).fill(0))) throw Error("Hall failure");
    const f=Array(n);
    back.forEach((i,j)=>{f[i]=j;B[i][j]=false;});out.push(f);
  }
  return out;
}
function test(parts){
  const p=cyclePermutation(parts),n=p.length,m=n/2;
  let odd=0,a=0;
  const colors=[];
  for(const l of parts){
    const flip=(l%2)?(odd++%2):0;
    for(let j=0;j<l;j++)colors[a++]=(j+flip)%2;
  }
  const extended=p.map((j,i)=>colors[i]!==colors[j]?j:-1);
  for(const c of [0,1]){
    const used=new Set(extended.filter(x=>x>=0));
    const remain=colors.flatMap((x,i)=>x!==c&&!used.has(i)?[i]:[]);
    extended.forEach((v,i)=>{if(v<0&&colors[i]===c)extended[i]=remain.shift();});
  }
  const erased=decompose(p.map((_,i)=>p.map((__,j)=>colors[i]!==colors[j]&&extended[i]!==j)),m-1);
  const residue=p.map((_,i)=>p.map((__,j)=>i!==j&&p[i]!==j&&erased.every(f=>f[i]!==j)));
  const retained=decompose(residue,m-1);
  const diff=(A,f)=>f.filter((j,i)=>A[i]!==A[j]).length;
  if(retained.reduce((s,f)=>s+diff(colors,f),0)!==odd) throw Error("wrong balanced distance");
  for(let i=0;i<n;i++){
    const a=p.map((_,j)=>+(i===j));
    for(let e=0;e<=m-2;e++){
      const remaining=[...erased,...retained].slice(e);
      if(remaining.reduce((s,f)=>s+diff(a,f),0)!==2*(n-2-e)) throw Error("singleton");
    }
  }
  return {parts,odd};
}
const parts=(n,lo=2)=>n===0?[[]]:Array.from({length:Math.max(0,n-lo+1)},(_,i)=>i+lo).flatMap(k=>parts(n-k,k).map(x=>[k,...x]));
const fixtures=[...Array.from({length:7},(_,i)=>2*i+4).flatMap(n=>parts(n)),[56],[3,53],[...Array(18).fill(3),2]];
for(const shape of fixtures)test(shape);
text({checkedCycleTypes:fixtures.length, degree57Fixtures:fixtures.slice(-3).map(test)});
```
