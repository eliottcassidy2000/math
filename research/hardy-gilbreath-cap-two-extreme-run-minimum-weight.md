# Exact minimum weight of a cap-three extreme run with a prescribed handoff

The [Pascal handoff theorem](https://github.com/eliottcassidy2000/math/blob/09c7a33f910fa21e00d4c6af5535c2b9f2faf5c3/research/riemann-gilbreath-cap-two-handoff-by-extreme-run-pascal-transform.md) reduces the remaining cap-two wait to the maximum death time of the extreme runs. Here is the exact coding bound for an individual run: how few 3s can die by fold D? It works for any run length, including non-powers of two.

Let L be the length of a 0/3 run and 1≤D≤L. Its nonzero masks that die by fold D have minimum Hamming weight
```
min over 0≤t<D of #{ j : 0≤j<L and t is a bit submask of j }.
```
The order of digits in the run is fixed. This is a minimum distance too: differences of two fast-dying masks are fast-dying, since the run has binary XOR dynamics after dividing by 3. The zero mask is excluded when counting 3s.

## Leading Pascal mask and disjoint subcubes

Write b_j=1 for a 3. The leading Pascal reads are c_t=⊕_(j⊆t) b_j. The transform is its own inverse over F2 (every nontrivial interval of the subset lattice has even size). The entire row at fold D is zero iff c_D,...,c_(L−1) vanish, by triangular invertibility of the leading reads on that folded row. Consequently the fast-dying b are evaluations on masks j<L of the squarefree Boolean polynomial
```
F(x) = sum_(t<D) c_t · product_(i in bit positions of t) x_i.
```

For nonzero F let t be the largest numerical index with c_t=1. For every disjoint mask y with t∪y<L, evaluate on the face {y∪z:z⊆t}. It lies inside the length-L prefix, since deleting bits decreases the index. The XOR on this face is 1: only monomials containing every position of t contribute, and strictly larger supersets of t have coefficient zero. Different y give disjoint faces. Thus every such y costs at least one 3. The monomial with index t has exactly one 3 in each of these faces, proving sharpness after minimizing. This extends the [dyadic strip Pascal-column identity](https://github.com/eliottcassidy2000/math/blob/821295022002034bb132c66caa8340554adb5ded/05-knowledge/results/heraclitus_gilbreath_dyadic_strip_minimax_drive_20261212.md) from single columns on a full period to arbitrary mixtures on shortened runs. No control input or prime-distribution assumption is needed.

The formula itself can be evaluated using only the masks at the tops of the dyadic subcubes of [0,D). Indeed a larger submask has fewer supersets. Each supersets count is a digit count: partition [0,L) by the first bit where its index is less than L; a compatible block contributes a power of two. This takes O(log²(L+1)) elementary mask operations without constructing the run.

## Dyadic lengths: a sharp sparse obstruction

For L=2^k, the exact minimum is **2^(k−floor(log₂ D))**. In particular one needs at least eight 3s to kill a nonzero run of length 32 by fold 4; a monomial at t=3 attains eight. Odd numbers of 3s survive to fold L−1, since c_(L−1) is their parity.

With precisely two 3s at indices a,b, the exact death time at dyadic length is **L−2^v**, where v is the least bit on which a and b differ. Indeed c_t=[a⊆t] XOR [b⊆t]. The largest distinguishing t is the mask with just bit v cleared: any larger mask differs from the full mask only below v, where a and b agree. In the independently sieved first 1,048,576 actual half-gaps (from prime 3 to 16,290,089), the cap-three row at depth 140 has just the two 3s at 733578 and 733582, in the seven-cell run 3,0,0,0,3,0,0. For that shorter interval the direct Pascal read gives 1,1,1,1,0,0,0 and death at fold four.

The bound detects when a nonzero extreme run **cannot** disappear too quickly for its observed support. It does not force occurrence of a cap-three row, or prove any actual-prime gap estimate. Handoff is a height test, not by itself the left-wall certificate.

```js
const sub=(a,b)=>(a&b)===a;
const pop=x=>{let z=0;for(;x;x&=x-1)z++;return z;};
function count(L,t){let n=0;for(let j=t;j<L;j++)if(sub(t,j))n++;return n;}
const death=b=>{const a=b.slice();for(let i=1;i<a.length;i*=2)
 for(let j=0;j<a.length;j++)if(j&i)a[j]^=a[j^i];
 return 1+a.lastIndexOf(1);
};
for(let L=1;L<=15;L++){
 const M=Array(L+1).fill(L+1);
 for(let x=1;x<1<<L;x++){
  const b=Array.from({length:L},(_,j)=>x>>j&1),d=death(b);
  M[d]=Math.min(M[d],pop(x));
 }
 for(let D=1;D<=L;D++){
  M[D]=Math.min(M[D],M[D-1]);
  const expected=Math.min(...Array.from({length:D},(_,t)=>count(L,t)));
  if(M[D]!==expected)throw Error([L,D,M[D],expected]);
 }
}
for(let L=2;L<=64;L*=2)for(let a=0;a<L;a++)for(let b=a+1;b<L;b++){
 const w=Array(L).fill(0);w[a]=w[b]=1;const y=a^b;
 if(death(w)!==L-(y&-y))throw Error([L,a,b]);
}
if(death([1,0,0,0,1,0,0])!==4)throw Error("million-gap obstruction");

```
