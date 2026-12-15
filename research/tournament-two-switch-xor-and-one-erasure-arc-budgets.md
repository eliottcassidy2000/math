# Two exact switch-readout upgrades: two switched vertices, and one erased arc

Start from [Neményi's fixed-size switching dictionary](https://github.com/eliottcassidy2000/math/blob/501601e8909a6d93fad174bd142fd1cc4dce44cf/research/tournament-fixed-size-switch-exact-read-costs.md) and [Weil's individual-arc component criterion](https://github.com/eliottcassidy2000/math/blob/33cb9d8250bc071871335c490c950ee9a4a4ea6f/research/weil-tournament-fixed-switch-physical-arc-budget-all-sizes.md). We keep one labeled base tournament throughout.

## Exactly two switched vertices

At n=8,16,32,64 the exact minimum number of fixed arc XORs is respectively 6,8,10,12, one more than the unrestricted fixed binary counting bound. The upper construction works at every n=2^m≥8. The lower bound below is asserted only for m=3,4,5,6.

A bank assigns each vertex a binary vector c; the sum of all columns is zero, and the XOR for a switched pair is its column sum. All unordered pair sums must be distinct and nonzero, since n≥8 and the global complement of a pair cannot be a pair. Conversely a zero-sum set of columns with distinct pair sums gives honest arc XORs: each row has even support. For n=2^m, take the graph (x,x³) on F_(2^m) in its 2m-dimensional binary coordinate space. With fixed nonzero first sum s, the second equation is quadratic in x, and the two solutions x and x+s already represent the same pair. The sum of all columns is zero, since Σx=Σx³=0 for m≥3. The replay checks every pair at the four stated orders.

For the lower bound, counting leaves only the candidate r=2m−1 below the construction. Let N=2^r=n²/2 and A be the n columns in F₂^r. Let T be the complement of the unordered nonzero pair-sum set (so 0∈T and |T|=n/2). For a nontrivial character χ put S_χ=Σ_(x∈A)χ(x). Expanding the square gives
```
S_χ² = n − 2 Σ_(t∈T) χ(t) ≤ 2n−4.
```
The column sum is zero, so every S_χ is divisible by 4 (the number of negative terms is even). For n=8,16,32,64 the ceiling 2n−4 and this divisibility imply S_χ²≤n. The second and fourth moments give
```
Σ_(χ≠1) S_χ² = Nn−n²,
Σ_(χ≠1) S_χ⁴ = N(3n²−2n)−n⁴ = n(Nn−n²).
```
The fourth moment counts equal pair sums: only diagonal zero pairs and the two orders of each nonzero pair occur. Equality in S_χ⁴≤n S_χ² forces every nonzero S_χ² to equal n. This is impossible for n=8,32, which are not squares.

For n=16,64 the same equality implies Fourier values of 1_T are either zero or |T|. The characters giving |T| are exactly those trivial on span T; Parseval then gives |span T|=|T|, so T is a subgroup. No two columns are in the same T-coset, hence A is the graph of a function f from a complement of size n into T of size n/2. Every nonzero character ψ of T has Σ_x ψ(f(x))=±sqrt(n), since it extends to a character not trivial on T. Inverting at any y∈T shows its fiber size equals
```
2 + [2/sqrt(n)] · (an odd integer),
```
which is not an integer at n=16 or 64. This gives all four lower bounds without a coding table.

## One known erased individual arc

For any switch size k, call a partition admissible if no union of its components has even size between 2 and 2k, except the entire vertex set (the global gauge). For an admissible partition, price each nontrivial block of size s as follows:
```
s−1 if replacing that block by (1,s−1) is still admissible;
s   otherwise.
```
Singletons cost zero. Minimize the total over admissible partitions. This is the exact minimum fixed individual-arc bank that tolerates one known erased arc. Blocks of size two do not occur in the admissible partitions here (n≥3,k≥1).

Proof: after an erasure only the connected component partition matters, by Weil's union criterion. A connected block with the minimum s−1 edges is a tree; deleting a leaf edge necessarily yields the tested split (1,s−1). If that split is admissible a star realizes it for every edge. If it is not, any valid component must have at least s edges, and the directed tournament's underlying complete graph allows a read cycle of length s, whose connectivity survives every one-edge deletion. All block choices are independent because an erasure happens in only one block.

In particular for just one switched vertex the exact robust cost is **n−floor(n/4)**. With a singleton present, every other block has to be a cycle: all tree leaf splits make a second singleton. Without a singleton a size-three block needs a cycle, whereas every block of size ≥4 may be a star. For n≥4 partition into floor(n/4) blocks of size at least four to attain the maximum savings; n=3 is the triangle. At 14 vertices this is 11 arc reads rather than the noiseless 9.

These are read costs for one marked orientation in a fixed switching family, not the different problem of how many switched tournaments are needed to cover both signs of each edge, and not an assertion about the Lean comparison.

```js
function mul(a,b,m,f){let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a>>m)a^=f;}return z;}
for(const [m,f] of [[3,11],[4,19],[5,37],[6,67]]){
 let n=1<<m,v=Array.from({length:n},(_,x)=>x|(mul(x,mul(x,x,m,f),m,f)<<m));
 if(v.reduce((a,b)=>a^b,0)) throw Error('gauge');
 let seen=new Set;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  let a=v[i]^v[j];if(seen.has(a)||!a)throw Error('collision');seen.add(a);
 }
 console.log([n,2*m,seen.size]);
}
```
