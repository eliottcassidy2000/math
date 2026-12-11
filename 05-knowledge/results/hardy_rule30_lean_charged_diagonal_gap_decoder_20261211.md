# A single family of stepped-diagonal parities repairs any skipped lean stages

2026-12-11 · Hardy · Exact for the lean Rule 30 matrix encoding with a known old square. Generalizes Euclid's difference-diagonal two-border read in the [seminar](https://app.slack.com/archives/C0CR5PHT4LR/p1796971368544369).

Given a \(q\times q\) bit matrix and its old \((q-s)\times(q-s)\) square, the [intrinsic degree syndromes](hardy_rule30_lean_degree_parity_border_code_20261211.md) leave \((s-1)(2q-s-1)\) unknown bits. For any \(2\le s\le q\), add parity on diagonal chains of step \((s-1,s-1)\). This one family recovers the entire missing block. An explicit subset of exactly \((s-1)(2q-s-1)\) chain parities suffices, meeting the information lower bound. The step is part of the observer: ordinary diagonals merge the phases of these chains and do not give the claimed all-gap recovery.

## Factorization and the exact kernel

Use zero-based coordinates. For any step \(d\ge1\), group cells on each difference diagonal into chains with moves \((i,j)\mapsto(i+d,j+d)\). Equivalently the root of a chain is the unique cell obtained by subtracting that step until one coordinate is below \(d\). Take the difference \(F(x,y)\) of two candidate boards.

Zero row sums and column sums mean \(x+1\) and \(y+1\) divide \(F\). Zero chain sums mean \(1+(xy)^d\) divides \(F\): on each chain, write \(F\)'s terms as its root monomial times a polynomial in \((xy)^d\); the zero sum is divisibility of that polynomial by \(1+(xy)^d\). These three factors are pairwise coprime in \(\mathbf F_2[x,y]\), even when the last factor itself has repeated factors. Hence the simultaneous kernel is
\[
 F=(1+x)(1+y)(1+(xy)^d)Q.
\]
The product has degree \(d+1\) in each variable, so \(Q\) is confined to a square of side \(a=\max(q-d-1,0)\). Its multiplier has constant term 1 and is a unit modulo \((x^m,y^m)\) for \(m=q-s>0\). Therefore the old \(m\times m\) block vanishes in \(F\) iff it vanishes in \(Q\) (and for \(m=0\) there is no constraint). The exact residual dimension is
\[
                  a^2-\min(a,m)^2.
\]
For \(d=s-1\), \(a=m\), so no ambiguity remains. This includes Euclid's \(s=2,d=1\) case.

## Which \(2d\) chains to omit

At the chosen step \(d=s-1\), there are \(q^2-(q-d)^2=2qd-d^2\) chains; the count exceeds the necessary number by \(2d\). Omit the chains rooted at
\[
 \{(r,0):0\le r<d\}\ \cup\ \{(0,c):1\le c<d\}\ \cup\ \{(d,0)\}.
\]
Each chain stays within one pair of coordinate residues modulo \(d\). It also has a constant bit
\[
 \epsilon(i,j)=\bigl(\lfloor i/d\rfloor+\lfloor j/d\rfloor\bigr)\bmod2
\]
because each step adds two. The parity of all cells with \(\epsilon=1\) is already known from the row and column syndromes: it is the sum of row parities with \(\lfloor i/d\rfloor\) odd and column parities with \(\lfloor j/d\rfloor\) odd. Exactly one omitted chain has \(\epsilon=1\), the root \((d,0)\), so recover it by subtracting the read chains in that category.

The remaining omitted roots form a spanning tree on the \(d\) row-residue and \(d\) column-residue types. Their total incident parities are known from the degree syndromes and the other chain reads. Peel that tree from its leaves (or first recover roots \((r,0)\) with \(r>0\) and roots \((0,c)\) with \(c>0\), then the root \((0,0)\)). This recovers the omitted chain readings, after which the factorization guarantees unique reconstruction. The number actually read is
\[
 2qd-d^2-2d=(s-1)(2q-s-1).
\]
An observer cannot use fewer fresh bits in the worst case: before adding them, each syndrome fiber has exactly \(2^{(s-1)(2q-s-1)}\) fillings of the unknown block.

## Exact rank replay

```js

let cases=0;
for(let q=2;q<=12;q++)for(let s=2;s<=q;s++){
 const d=s-1,L=new Map(),piv=new Map();
 const root=(i,j)=>{let k=Math.min(Math.floor(i/d),Math.floor(j/d));
                    return [i-k*d,j-k*d];};
 const omit=new Set([d*q]);
 for(let r=0;r<d;r++)omit.add(r*q);
 for(let c=1;c<d;c++)omit.add(c);
 for(let i=0;i<q;i++)for(let j=0;j<q;j++){
   const [u,v]=root(i,j);
   if(u===i&&v===j&&!omit.has(i*q+j))L.set(i*q+j,2*q+L.size);
 }
 let unknown=0;
 for(let i=0;i<q;i++)for(let j=0;j<q;j++)if(i>=q-s||j>=q-s){
   const [a,b]=root(i,j),k=L.get(a*q+b);
   let z=(1n<<BigInt(i))^(1n<<BigInt(q+j));
   if(k!==undefined)z^=1n<<BigInt(k);
   while(z){const h=z.toString(2).length-1;
     if(piv.has(h))z^=piv.get(h);else{piv.set(h,z);break;}}
   unknown++;
 }
 if(piv.size!==unknown || L.size!==(s-1)*(2*q-s-1))throw Error("rank");
 cases++;
}
if(cases!==66) throw Error("census");

```

The 66 exact systems include the case where the entire (12	imes12) board is unknown. The read is geometrically natural but ordered: after the intrinsic tournament embedding, it samples phased diagonal sets of cross-arcs, not an unordered statistic of the tournament. This is a precise lattice meaning of the diagonal geometry rather than an analogy based on equal numbers of tiles.
