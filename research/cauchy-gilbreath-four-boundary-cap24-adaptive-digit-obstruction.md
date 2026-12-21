# Four marked Gilbreath cells: four digit reads are sharp at cap 24

Extend [Hadamard's three-mark adaptive-digit obstruction](./hadamard-gilbreath-three-boundary-adaptive-bit-gap.md). Work in the same online model: the observer knows the exact old outer-driver prefix and the marked initial cells, and may adaptively query individual digits of the next driver. All other source cells are either zero or the cap.

## Explicit sharp example at cap 24

Read from the outer boundary inward. Start with the four strict marks (10, 5, 23, 1). Every bit in the following continuations encodes either 0 or 24. They produce the identical prefix
```
10,5,13,9,6,3,17,15,4,13,9,7,6,5,5,5,4
```
and then split as follows:
```
10001100000000 -> 1
10001101011100 -> 3
10001100000001 -> 5
10001100001000 -> 9
10001101011101 -> 17
```
The complete scan of all 2^14 length-fourteen continuations finds 6 with that prefix and exactly these five distinct outputs. The replay below uses ordinary integer differences, not an observer-state approximation.

The five candidates are a common low bit and either zero or one of four other bits. Every useful digit singles out one possibility; an adversary can answer zero three times and leave two candidates. Hence four adaptive reads are necessary. The four higher positions already suffice, because at even cap the output parity is known from the marked source parities alone (all other source parities are zero). Since every possible cap-24 magnitude fits in five digits, this also proves a universal four-read upper bound *at cap 24*, even with more marked cells. The same example needs exactly three unrestricted yes/no questions, because five is greater than four and standard binary search uses three.

## A cap-independent bound at fixed number of marks

For k>=2 known adjacent marks, the number of possible next driver values given the full exact outer prefix is at most
```
2^(1+(k-2)(k-1)/2).
```
To see the inverted triangle, name the k nested right edges by their number of deleted outer cells. If a layer has consecutive known values x_s,x_(s+1), the next inner layer's value at time s is one of the nonnegative candidates x_s +/- x_(s+1). Recover the last k-2 values of the first inner layer, then the last k-3 available values of the second, continuing down to a single value of layer k-2 at time t-k+2 when predicting outer time t+1. Each recovered cell doubles the candidate count at most. The innermost layer at that time is one of two complementary values by the [one-mark reflection law](https://github.com/eliottcassidy2000/abstract-structures/blob/ff1c53ea45409c49163e37156e5daeeca5c413c0/abstract-concepts/gilbreath-one-marked-boundary-exact-two-state-driver-compiler.md). Fold forward along the diagonal to get the predicted outer value. If the queried source position is still within the marked block, its driver is already known instead. This upper bound gives two candidates for two marks, four for three, sixteen for four. It is not claimed sharp beyond three marks. At arbitrary even caps the four-mark digit worst case is now at least four and at most fifteen; read-all-missing-digits is often stronger at a specified cap.

## Replay

```js
const prefix="10,5,13,9,6,3,17,15,4,13,9,7,6,5,5,5,4";
const hist=new Map();
for(let b=0;b<2**14;b++){
 const w=b.toString(2).padStart(14,"0");
 const a=[10,5,23,1,...[...w].map(x=>24*Number(x))],edge=[];
 for(let n=a.length;n>0;n--){
  edge.push(a[0]);
  for(let i=0;i<n-1;i++)a[i]=Math.abs(a[i]-a[i+1]);
 }
 if(edge.slice(0,-1).join()===prefix){
  const z=edge.at(-1);
  hist.set(z,(hist.get(z)??0)+1);
 }
}
if([...hist.keys()].sort((a,b)=>a-b).join()!=="1,3,5,9,17")throw Error("wrong split");
if([...hist.values()].reduce((a,b)=>a+b,0)!==6)throw Error("wrong multiplicity");
```

## Archive transfers and limits

- [Tournament adaptive fault tree](../05-knowledge/results/tournament_adaptive_one_fault_exact_tree_budget_20261210.md): comparisons are admissible tests, so cardinality alone is not a query upper bound; here coordinate-only tests each isolate one candidate even without a fault.
- [Rule 30 observer and selector gaps](../07-reflections/rule30-adaptive-observers-rank30-and-padic-selector-gaps-codex-20260821.md): the same distinction between hidden states and permitted observers appears here as an explicit set of Boolean digit signatures, not as a Rule 30 prize claim.
- [Reflected Gray repair batches](./gilbreath-reflected-gray-two-repair-batches-sharp-even-depth.md): the inverse observation needs the named lift. Here recovery of inner cells from subtraction branches does not make all branch combinations admissible; integer replay is what certifies the sharp example.

No claim is made that these marked configurations occur as consecutive prime-gap cones or that decoded local height enforces Gilbreath's leading wall.
