# A two-axis metric for p-state tournament metagraphs

The original comparison is between marked perspectives at order n and unmarked objects at order n+1. Those operations agree numerically twice for ordinary tournaments, then diverge. The exact replacement is a pair of operators on the same orbit spaces. Horizontal edits count **arcs changed**; vertical deletion remembers **how many vertices support the information**. The multiplicity of the zero vertical mode at the child level is exactly the number of new classes beyond the preceding level. Calculations jointly developed with the p-state subinvestigation.

## Definitions and class counts

Let C be an alphabet of size p (not necessarily a prime), with an involution iota used to read an arc backwards. Write f for the number of fixed colors. A labeling chooses one color on each unordered pair relative to a reference orientation. Relabel vertices, applying iota whenever the reference orientation reverses. Let A_n count isomorphism classes, P_n count classes with one marked vertex.

For σ∈S_n partition unordered pairs into orbits. An orbit is twisted when the first return exchanges its two endpoints. The number of twisted orbits is exactly the number of even-length vertex cycles: the opposite-pair orbit in each even cycle returns swapped; no other pair does. With u(σ) untwisted and v(σ) twisted:

    F(σ) = p^u(σ) f^v(σ)
    A_n = (1/n!) Σ_σ F(σ)
    P_n = (1/n!) Σ_σ fix(σ) F(σ).

The exact loss from forgetting which label is marked is nA_n−P_n=(1/n!)Σ(n−fix(σ))F(σ). Each unmarked child occurs among all pointed extension fibers with multiplicity the number of vertex orbits of its automorphism group, not its order n. Above a specified parent H on n old vertices, pointed extensions form the quotient C^n/Aut(H); the quotient of the Hamming distance minimizes over all parent relabelings. Its cardinality is (1/|Aut(H)|)Σ_g p^(number of cycles of g on the old vertices).

    n               2      3      4       5       6
    binary A_n      1      2      4      12      56
    binary P_n      2      4     12      48     296
    ternary A_n     2      7     42     582   21480
    ternary P_n     3     15    138    2682  125172

Binary here has the transposition of colors, ternary has one fixed color and one reversed pair. At order 5, the 48 pointed classes at order 5 are not the 56 unpointed children at order 6.

## The two-axis answer

Give each orbit its mass under the uniform law on labeled boards. A horizontal step changes any one arc to any other color. Use the weighted adjacency: each edit is counted, including edits that stay in the same orbit. Let M=binom(n,2). Its eigenvalue (p−1)M−pj has multiplicity [z^j]Q_n(z), where

    Q_n(z)=(1/n!) Σ_σ
      ∏_(untwisted O) (1+(p−1)z^|O|)
      ∏_(twisted O)   (1+(f−1)z^|O|).

Proof: split each color space into constants plus its mean-zero subspace of dimension p−1. The tensor for a set of j nonconstant edges has the stated eigenvalue. In the fixed-space trace under σ, each pair orbit is either entirely constant or entirely nonconstant; in the latter case the trace is that of the return map on a single mean-zero subspace (p−1, or f−1 in the twisted case). Average traces. For a marked extension fiber the formula is the same with M=n and product over old vertex cycles, all untwisted.

For the vertical direction, let U_n send f at level n to the average of f over the n+1 deletions of a child. Its adjoint D_n averages h at level n+1 over all uniform labeled extensions of a fixed parent. Group tensor support by k, the number of vertices incident with a nonconstant edge. Deleting one vertex preserves a specified k-support with probability 1−k/(n+1); equivalently D_n retains tensors supported on the original n vertices, as any nonconstant factor on a new arc averages to zero. Thus D_n U_n has eigenvalues 1−k/(n+1) with multiplicities A_k−A_(k−1) for 1≤k≤n, plus one constant mode (A_0=1). Reason: the invariant full-support space on any k-subset is unique up to canonical relabeling; splitting by the supports gives A_n=1+Σ_{k=1}^n dim(full-support at k), and subtracting levels gives the formula. At level n+1 the product U_n D_n adds kernel of dimension exactly A_(n+1)−A_n. These are independent directions in which the next level cannot be read by **any linear combination** of averaged one-vertex-deletion statistics.

The stable multiplicity by both edge degree j and support is [z^j](Q_k−Q_(k−1)). This quantifies new information, not just its presence. In ordinary tournaments, 4→5 adds 8 modes with edge degrees 4,5,6,8 of multiplicities 3,1,3,1. The 5→6 step adds 44 modes, with polynomial
```
    z⁴+4z⁵+7z⁶+8z⁷+11z⁸+6z⁹+4z¹⁰+2z¹¹+z¹².
```
The ordinary unweighted simple metagraph does not measure these multiplicities: it forgets how often an edit or deletion leads to the same orbit. The actual metric can also be constructed from pointed extension fibers: re-mark at zero cost and charge one to edit a single attachment color. Any single global arc edit lifts by marking either endpoint, and changing which vertex is marked changes no unmarked object. Hence the post-collapse distance is exactly the minimum Hamming distance over all vertex relabelings.

For n≤m, U_(n,m) averages over n-subsets and D_(n,m) integrates the new independent colors. The same calculation gives eigenvalue (n)_k/(m)_k on support k, where (x)_k is the falling factorial. Counting nested subsets proves exact composition through intermediate sizes. Edgewise color kernels preserving the uniform law and commuting with reversal also commute with U and D, because integrating a newly introduced edge color commutes with applying its kernel. The kernel counts linear information invisible to averaged deletion; it does not imply that two individual children have identical deletion decks.

An independent converse grading splits the mean-zero color space into reversal-even dimension (p+f)/2−1 and reversal-odd dimension (p−f)/2. Replace each pair-orbit factor by 1+((p+f)/2−1)x^ℓ+ε((p−f)/2)y^ℓ, with ε the twist sign. At (x,y)=(1,−1) the result counts self-converse classes, by the trace of simultaneous reversal on the invariant functions. This separates information lost by converse-merging from information lost by deletion.

For fixed p, the first asymptotic deficit of marked perspectives is also sensitive to reversal. Write M=binom(n,2). If f>0, nA_n−P_n is asymptotic to (p^M/n!)·2 binom(n,2)(f/p)p^(−(n−2)), from a single transposition. If f=0 it is asymptotic to (p^M/n!)·6 binom(n,3)p^(−(2n−4)), from a single 3-cycle. For the remainder at support size s, at most binom(n−s,2)+s/2 pairs can be fixed individually, and all other pair orbits have length ≥2, for a pair-orbit loss at least s(2n−s−2)/4. For s≤n/5 the stronger crossing loss is ≥s(n−s)/2, or ≥2s(n−s)/3 when f=0 and only odd vertex cycles contribute. The smallest nonleading s is 3 (f>0), or 5 (f=0). Sum over at most n^s permutations times s; these bounds give a vanishing relative remainder. Thus adding even one fixed color changes the symmetry responsible for the first deficit.

## Exact census replay

```js
function* perms(a){if(!a.length){yield [];return;}for(const i of a)for(const tail of perms(a.filter(j=>j!==i)))yield [i,...tail];}
function census(n,p,f){
 const V=Array.from({length:n},(_,i)=>i),E=[];for(const i of V)for(const j of V)if(i<j)E.push([i,j]);
 const index=new Map(E.map(([i,j],k)=>[n*i+j,k]));let b=0,c=0,ord=0;
 let W=Array(E.length+1).fill(0);
 for(const v of perms(V)){
   ord++;const seen=new Set();let w=[1],u=1;
   for(let h=0;h<E.length;h++){if(seen.has(h))continue;let [i,j]=E[h],l=0,k;
    do{k=index.get(n*Math.min(i,j)+Math.max(i,j));seen.add(k);[i,j]=[v[i],v[j]];l++;k=index.get(n*Math.min(i,j)+Math.max(i,j));}while(k!==h);
    let s=i<j?p:f;u*=s;let out=Array(w.length+l).fill(0);
    for(let k=0;k<w.length;k++){out[k]+=w[k];out[k+l]+=w[k]*(s-1);}w=out;
   }
   for(let i=0;i<w.length;i++)W[i]+=w[i];b+=u;c+=v.filter((j,i)=>i===j).length*u;
 }
 return [b/ord,c/ord,W.map(w=>w/ord)];
}
const b=Array.from({length:5},(_,i)=>census(i+2,2,0).slice(0,2));
const t=Array.from({length:5},(_,i)=>census(i+2,3,1).slice(0,2));
if(JSON.stringify(b)!=="[[1,2],[2,4],[4,12],[12,48],[56,296]]")throw Error("binary");
if(JSON.stringify(t)!=="[[2,3],[7,15],[42,138],[582,2682],[21480,125172]]")throw Error("ternary");
const q=census(5,2,0)[2],s=census(6,2,0)[2];
if(s.map((v,i)=>v-(q[i]??0)).join()!=="0,0,0,0,1,4,7,8,11,6,4,2,1,0,0,0")throw Error("birth 6");
```
