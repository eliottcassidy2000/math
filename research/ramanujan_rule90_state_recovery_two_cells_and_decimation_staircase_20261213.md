# Two cells recover a Rule 90 state; decimation gives an exact readout staircase

The [inverse temporal-clock calculation](https://github.com/eliottcassidy2000/math/commit/8975bb5f1e82ced886e6afcbd8ac72d4e2a499c1) finds the smallest ring with a given odd clock or universal one-cell time word. This note asks a different question: **recover the whole spatial state** from fixed named cell traces. Compare the [period-versus-cokernel card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/README.md), the [Pascal phase archive](../05-knowledge/results/gilbreath_pascal_mersenne_phase_clock_20261212.md), the [cover-shadow result](ramanujan_78557_rule90_shadows_exact_arithmetic_fibers_20261213.md), and the [one-cell recurrence card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/one-cell-circulant-recurrence-and-rule90-readout.md). An ultimate orbit, a word at one cell, and a spatial state are different data.

## 1. Model and exact probe theorem

On an N-cell binary ring let T be the shift and R=T+T^−1. Promise R^P v=v, where P=2^s·3^k. Read fixed cells at times 0,m,2m,… with m=2^b·3^a. Write N=2^h n with n odd, and define
```
l = 2^min(h,s),   g = min(l,2^b),   u = l/g.
```
In an algebraic closure, let Z be the set of spatial roots z of z^n=1 for which λ(z)=z+z^−1 has multiplicative order dividing 3^k (exclude z=1). Partition Z by μ=λ(z)^m, and write c_μ for the number of roots over μ. Then:

1. The exact minimum number of fixed named cells needed for complete recovery is **max_μ g c_μ**. Consecutive cells attain it.
2. Use consecutive cells i=0,1,…,max_μ g c_μ−1, and read at the first
```
d_i = u · #{μ : g c_μ > i}
```
sample times at cell i. This decreasing-height staircase attains the total bit lower bound **l·|Z|**. The count uses actual temporal roots, including all Frobenius conjugates.
3. In particular, without decimation, *two consecutive cells* suffice on every nonzero promised space, and one cell never suffices. Two cells whose separation is j work exactly when no spatial order represented in Z divides j. The latter assertion concerns no decimation, including even ring lengths.

## 2. Proof: the clock changes the coefficient ring

Over the algebraic closure the full cyclic shift has one length-2^h block at each n-th root. Multiply the equation R^P−I by T^P; its polynomial is [(X²+1)^(3^k)−X^(3^k)]^(2^s), with the odd-base polynomial separable: its derivative is X^(3^k−1) and zero is not a root. Thus the promised space is exactly the selected length-l blocks. Any coordinate functional is cyclic for T on the dual of this space, because all its spatial translates read every coordinate. Hence on the dual the spatial tap i at time mt is represented by X^i f(X)^t in the algebra with factors (X−z)^l, where f(X)=(X+X^−1)^m.

Separate μ clusters with the Chinese remainder projectors in f. At a root z in the cluster, the element f−μ has valuation g (or is zero when g=l): before the 2^b-power the derivative is nonzero, since z≠1 and λ≠0. The local factor is free of rank g over the clock ring K[w]/w^u, w=f−μ. Indeed the elements (X−z)^i w^j for 0≤i<g, 0≤j<u have distinct valuations i+gj and give a basis. A cluster is therefore free of rank g c_μ. Fewer taps cannot generate its reduction modulo w, regardless of time sampling. The restrictions of 1,X,…,X^(g c_μ−1) do generate: modulo w they form the monomial basis modulo ∏(X−z)^g. Lift this basis successively modulo powers of w. Thus consecutive cells attain the minimum, and all assertions descend to F2 by rank invariance.

To obtain the staircase rather than a rectangular oversample, process cells in increasing order. At cell i the clusters of rank ≤i are already fully decoded. Subtract them from the new trace. The remaining trace has recurrence degree d_i, with factors (X−μ)^u for all active μ; d_i consecutive values recover the whole remainder, and temporal projectors recover each active component. This determines one more spatial input in each cluster and completes those of rank i+1. All sets are Frobenius-stable. Summing d_i counts l·|Z| bits, which is also the binary cardinality lower bound. For two separated cells without decimation, each cluster is {z,z^−1}; modulo w the two probe vectors have determinant z^j+z^−j, nonzero precisely when z^j≠1 in odd spatial order. This proves the spacing test even with nilpotent thickness.

For ternary odd clocks, doubling acts transitively on primitive 3^j-th roots, so all their inverse spatial pairs have one common spatial order M_j. The marked sizes of the temporal clusters now follow without large-field computations. For an order 3^j present before decimation and j>a, each resulting temporal root has 2·3^a spatial roots above it. All levels j≤a merge at μ=1, with 2·Σ φ(3^j) spatial roots (sum only over present levels). In particular when a higher level survives the exact tap cost is 2·3^a·g. The one-cell-output problem does not have this multiplicity obstruction.

## 3. What the count gives on the minimum odd carriers

Use [Shannon's spatial-order checks](https://github.com/eliottcassidy2000/math/commit/8975bb5f1e82ced886e6afcbd8ac72d4e2a499c1), plus M_0=3 and M_1=5. For an odd ring, each allowable level j contributes 2φ(3^j) binary state dimensions (include φ(1)=1). The following counts include only *exact* period in the last column, subtracting the states of smaller ternary period. The finite-field checks of the large spatial orders are inherited, not rerun by vector-space allocation.

| Asked period | Minimum ring | Present temporal orders in the promised space | Bits for full recovery | Exact-period states |
| ---: | ---: | --- | ---: | ---: |
| 3 | 5 | 3 | 4 | 15 |
| 9 | 63 | 1,9 | 14 | 2¹⁴−4 |
| 27 | 87,381 | 1,9,27 | 50 | 2⁵⁰−2¹⁴ |
| 81 | 2,573,485,501,354,569 | 1,81 | 110 | 2¹¹⁰−4 |

At period 27, sampling every third step on the minimum ring needs exactly six cells. The sharp staircase is 9 reads each at the first two, then 8 each at the next four: 50 bits altogether. Sampling every ninth step needs eighteen cells, with fourteen columns of height three and four of height two, again 50 bits. This is a literal schedule shape for a binary matrix of samples. It is not a theorem about Pell indices, global Pollock sums, Fermat-prime existence, or a Sierpiński cover. On the five-site base four binary reads recover the full even-parity plane and its fifteen nonzero states; a physical Petersen edge relation needs its separate determinant mark.

## Independent rank replay (small rings)

The replay constructs the actual binary observation matrix, rather than recalculating only the mode counts. It certifies 837 nontrivial small combinations including both binary and ternary decimation.

```js
const Mm=[3,5,63], phi=[1,2,6];
const span=rows=>{let S=new Map();for(let x of rows)while(x){let j=x.toString(2).length;if(S.has(j))x^=S.get(j);else{S.set(j,x);break;}}return S.size;};
let checks=0;
for(const N of [5,10,12,15,21,30,36,45,63,90,126])for(const s of [0,1,2])for(const k of [0,1,2])for(const a of [0,1,2])for(const b of [0,1,2]){
 const A=(1n<<BigInt(N))-1n, R=x=>(((x<<1n)&A)|(x>>BigInt(N-1)))^((x>>1n)|((x&1n)<<BigInt(N-1)));
 const shift=(x,j)=>(((x<<BigInt(j))&A)|(x>>BigInt(N-j)));
 let nn=N,h=1;while(nn%2===0){nn/=2;h*=2;}
 const L=Math.min(h,2**s),g=Math.min(L,2**b),u=L/g,P=2**s*3**k,m=2**b*3**a;
 let cm=Array(3).fill(0);
 for(let j=0;j<=k;j++)if(nn%Mm[j]===0){if(j<=a)cm[0]+=2*phi[j];else cm[j-a]=2*3**a;}
 const K=g*Math.max(...cm);if(!K)continue;
 const sched=Array.from({length:K},(_,j)=>u*cm.reduce((v,c,i)=>v+(j<g*c?phi[i]:0),0));
 let pow=[1n];for(let j=1;j<=Math.max(P, m*P);j++)pow.push(R(pow[j-1]));
 const B=Array.from({length:N},(_,i)=>shift(pow[P]^1n,i));
 const base=span(B),obs=sched.flatMap((T,i)=>Array.from({length:T},(_,t)=>shift(pow[m*t],i)));
 if(sched.reduce((x,y)=>x+y,0)!==N-base||span([...B,...obs])!==N)throw Error("optimal staircase");
 const fewer=Array.from({length:K-1},(_,i)=>Array.from({length:P},(_,t)=>shift(pow[m*t],i))).flat();
 if(span([...B,...fewer])>=N)throw Error("fewer cells reconstructed");
 checks++;
}
console.log({checks});
```

## Shifted contrast: one cell on an odd carrier

The [shifted inverse clock](https://github.com/eliottcassidy2000/math/commit/79be4312ebb346e0f159eceff1640f9191fb2856) uses S=TR=1+T². For each nonzero temporal λ there is only one spatial z, the unique square root of λ+1. Thus on an **odd** spatial ring two inverse roots no longer collide, and one fixed cell suffices to recover the entire promised periodic state without decimation. This is independent of whether that ring realizes every target time word. On an even carrier this uniqueness does not remove the thickened root: for promised period 2^s·3^k the selected spatial blocks have length l'=2^min(h,s+1), since the shifted polynomial is a square at each root. With sampling stride 2^b·3^a the valuation factor becomes g'=min(l',2^(b+1)). Use the same staircase theorem with each μ counted over the single spatial root per eligible λ. In particular, at stride one on any even ring with nonzero promised space, two adjacent cells are again necessary and sufficient. The shift trades ordinary inverse-root ambiguity for inseparability at repeated roots.
