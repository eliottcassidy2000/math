# Even quadric pencil erasures: all generalized weights and the integral target

[Ramanujan's sharp erasure theorem](https://github.com/eliottcassidy2000/math/commit/f869807527b0b376e9e964cdaaaf229c76a366df) identifies the first bad deletions from a projective pencil through a marked point of an elliptic quadric. For \(q\) even we determine the **rank after every deletion**, all generalized Hamming weights, and the exact \(2\)-local outcome for every minimum bad deletion. [Heraclitus](https://github.com/eliottcassidy2000/math/commit/4f3d3542efbc9e22c0925dbccdc83cf1c91fe931) and [Ramanujan](https://github.com/eliottcassidy2000/math/commit/5659d12fe6a781fdf5cb4d1bcfb8d907650e5bc7) concurrently obtained the same integral lift at the minimum deletion size. Using all planes with a varying (h)-entry below sharpens its robustness. This is a statement about erasing profiles before the orbit-average cell certificate, not about erasing marked directions from the quadric.

Let \(K=\mathbb F_{q^4}\), \(E=\mathbb F_{q^2}\), \(N=N_{K/E}\), and \(H=E^\times/\mathbb F_q^\times\). Label a projective point by \([N(v)]\). The marked quadric is \(O_1\), and the pencil center is \(P=[1]\). Write \(J\) for the all-ones profile and \(e_g\) for the profile coordinate vector at \(g\in H\).

## The complete binary profile code

There is one distinguished projective line \(E\) through \(P\), the spread line, with profile \(J\) exactly: its norm is squaring in \(E\), a permutation of \(H\). The remaining pencil lines split into \(q+1\) blocks of \(q\) lines. The block \(g\) consists of the nonspread lines \(\langle1,v\rangle\) with \([v+v^{q^2}]=g\); the trace kernel is \(E\). The block is the pencil in one projective plane through the spread line, minus the spread line. The plane in block 1 is tangent to \(O_1\) at \(P\).

Every line in block \(g\) has profile \(e_g\) **modulo two**. To check this from the polynomial formula, a functional on the label set is \(c+F(y)\), with \(F\) homogeneous of degree \(q-1\) in two coordinates. The value on a line is \(c-[t^{q-1}]F(N(1+tv))\). For \(F=\lambda^{q-1}\) with \(\lambda\) linear, the \(t^{q-1}\) coefficient is \(\lambda(v+v^{q^2})^{q-1}\): in every other possible term the number of constant and quadratic factors is the same positive integer, forcing a binary carry in the multinomial coefficient. Powers \(\lambda^{q-1}\) span this full binary-form space over \(\mathbb F_q\) (all binomial coefficients are nonzero, and \(q\) distinct affine slopes give an invertible Vandermonde). The claim follows by linearity, since \(c-F=c+F\) in characteristic two.

Consequently the binary evaluation code is, up to coordinate order,
\[
\big\{\,((a_g \text{ repeated }q\text{ times})_{g\in H},\,\textstyle\sum_{g}a_g):a\in\mathbb F_2^{q+1}\,\big\}.
\]
The rank after any erasures is the number \(k\) of blocks with a surviving line, plus one exactly if the spread survives and \(k<q+1\). In particular \(e_1\) is in the surviving mod-two span precisely if block 1 survives, or if that is the only missing block and the spread line survives.

An \(i\)-dimensional subcode of profile functionals has minimum support
\[
d_i=qi+1,\qquad 1\le i\le q+1 .
\]
At least \(i\) blocks must be used. If exactly \(i\) are used, they are freely parametrized and the spread coordinate must appear. Omitting the spread requires at least \(i+1\) blocks, whose support already exceeds \(qi+1\). Equality is therefore exactly \(i\) complete blocks plus the spread coordinate, and the weight enumerator is \(\sum_{j=0}^{q+1}\binom{q+1}{j} z^{qj+(j\bmod2)}\).

## The integral outcome at the first erasure size

Delete one entire block \(h\) and the spread line. If \(h=1\), every survivor is a secant through \(P\), so its marked entry is 2 and its total is \(q+1\). Thus the rational span itself cannot contain any nonzero multiple of \(e_1\). This argument also applies to the odd-characteristic tangent-plane deletion.

If \(h\ne1\), the surviving \(\mathbb Z_{(2)}\) profile lattice is exactly
\[
\{\,w:w_h\equiv0\bmod2\,\}.
\]
The inclusion is the binary block rule. For the reverse, in the surviving block 1, the plane tangent to \(O_1\) is *not* tangent to \(O_h\). To see this, the unique \(O_h\) point of the spread line has representative \(z\in E\) with \([z^2]=h\). A tangent plane of \(O_h\) containing that line would have to touch there, and its trace-value direction is \([z]\): the polar equation is \(z(v+v^{q^2})\in z^2\mathbb F_q\). The block-1 trace direction is 1. Thus the section of \(O_h\) by the block-1 plane is a conic. Exactly one of its points is on the spread line, leaving \(q\) on the nonspread lines of block 1. Each such line has 0 or 2 points of \(O_h\): parity is even, and a projective line meets an elliptic quadric in at most two points. So half the lines have marked-\(h\) entry 0 and half have 2. Choose two such profiles. Their difference is even in every coordinate and is \(2\bmod4\) at \(h\). One vector from each of the \(q\) surviving blocks, followed by this difference divided by 2, completes a basis modulo 2; putting back the factor 2 gives a determinant of valuation one. This proves the index is two and the claimed equality.

In particular the exact target \(e_1\) still lifts for **every nontangent first-size deletion**, despite loss of full rank modulo two. Summing the norm-torus orbits of the surviving weight vectors and taking the usual plane-minus-origin-lines combination gives the exact \(q\)-denominator affine cell certificate. The same minor proof works if extra lines are erased but each nonmissing block is still represented and block 1 still contains two profiles with different \(h\)-entries.

More generally, for block \(g\), the plane is tangent to orbit \(g^2\), which explains the off-diagonal integer counts in the replay: a nonspread line has entry 2 in orbit 1 when \(g\ne1\); for \(h\notin\{g,1\}\), entry 2 occurs zero times across the block if \(h=g^2\), and \(q/2\) times otherwise.

## Exact replay and archive bridges

The script builds the actual fields and profiles. It checks the block decomposition and 98 off-diagonal block counts in the fields of sizes 2, 4 and 8.

```js
(() => {
const check=(b,m)=> {
 const q=1<<b,Q=q**4;
 function mul(a,b){let x=0;for(;b;b>>=1){if(b&1)x^=a;a<<=1;if(a&Q)a^=m;}return x;}
 function pow(a,n){let x=1;for(;n;n>>=1,a=mul(a,a))if(n&1)x=mul(x,a);return x;}
 const F=[],labels=new Map(), lab=new Int16Array(Q), seen=new Uint8Array(Q);
 for(let a=0;a<Q;a++){
  if(pow(a,q)===a){F.push(a);seen[a]=1;}
  if(a){const y=pow(a,(q*q+1)*(q-1));if(!labels.has(y))labels.set(y,labels.size);lab[a]=labels.get(y);}
 }
 if(F.length!==q||labels.size!==q+1)throw Error("bad field");
 const at=lab[1],groups=Array.from({length:q+1},()=>[]);
 let central=0, checks=0;
 for(let v=0;v<Q;v++)if(!seen[v]){
  const w=Array(q+1).fill(0);w[at]++;
  for(const a of F)w[lab[v^a]]++;
  for(const a of F)if(a)for(const t of F)seen[mul(a,v)^t]=1;
  if(pow(v,q*q)===v){central++;if(w.some(x=>x!==1))throw Error("spread");continue;}
  const h=w.findIndex(x=>x&1);
  if(h<0||w[h]!==1||w.some((x,i)=>i!==h&&x!==0&&x!==2))throw Error("profile");
  groups[h].push(w);
 }
 if(central!==1||groups.some(G=>G.length!==q))throw Error("bad class count");
 for(let g=0;g<=q;g++)for(let h=0;h<=q;h++)if(g!==h){
  const twos=groups[g].filter(w=>w[h]===2).length;
  const gl=[...labels.entries()].find(([,i])=>i===g)[0];
  const want=h===at?q:h===labels.get(mul(gl,gl))?0:q/2;
  if(twos!==want)throw Error(JSON.stringify({q,g,h,twos,want}));
  checks++;
 }
 return {q,classes:q+1,checks};
};
return [[2,0b10011],[4,0x11b],[8,0x1053]].map(([q,m])=>check(Math.log2(q),m));
})()
```

- [Pell-layer fixed addressing](https://github.com/eliottcassidy2000/math/commit/32b02672e6face6c1c9683b4e8298a63a271e3f4): a fixed address can isolate a hidden label. Here trace gives the label of a whole profile block, and the spread gives one shared parity read.
- [Rule 30 joint CRT marks](https://github.com/eliottcassidy2000/math/commit/3e05507bac8964e7a55fcb9b06713b80b61a7783): keep correlations between individually repeated marks. Here the sole parity sum changes every minimal support by one.
- [Parker quotient-ring lifts](https://github.com/eliottcassidy2000/math/commit/ef480c2869f1aed5ad4365a8db1476b4216499a6): a mod-two target in the span is not an integral proof. Subtracting two surviving profiles and dividing by two makes a unit minor on the missing channel, which is the required extra step.

Unlike sparse five-color repair by adding reads, this is retention after removing reads. The selected-target result is separate from full Smith multiplicities in the nonerased affine-line lattice.

## Sharp robustness after a nontangent block is gone

Suppose \(q\ge4\) is even, and the spread and block \(h\ne1\) have been erased. The index-two lattice above survives **any \(q-1\) further erasures**. Indeed fewer than \(q\) erasures cannot empty any surviving block. The off-diagonal distribution gives an even-difference witness in *any* block \(g\notin\{h,\sqrt h\}\) retaining both entry values at \(h\); there are \(q-1\) such blocks. Each requires at least \(q/2\) deletions to suppress its witness, so \(q-1\) erasures cannot suppress them all. The divided-row minor then gives the same exact lattice. This bound for guaranteed marked-target recovery is sharp: \(q\) further erasures can erase all of block 1, removing \(e_1\) even modulo 2. For \(q=2\), the guarantee is zero further erasures: the two block-1 profiles (coordinates ordered \(1,h,g\)) are \((1,2,0),(1,0,2)\), and the other block has profile \((2,0,1)\). Erasing \((1,0,2)\) leaves a rational span that misses \(e_1\).
