# Erdős #25: sharp split-rectangle cost for uniform CRT fibres

**PROVED, scoped approximation result.** The \(1/(2K)\) excess of the uniform family in [Weil's whole-fibre quantization](weil_erdos25_nested_rectangle_quantization_20261211.md) is sharp even for arbitrary measurable split rectangles, including rectangles that depend on hidden prime-coordinate information. The same argument gives stability when some of the target is missed. For nonuniform fibres the ability to split genuinely can help. This measures a method for [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25); it does not settle the problem.

## Uniform triangle, including hidden coordinates

Let the two factors be independent probability spaces with uniform readouts \(X,Y\) on \([0,1]\). The target is \(T=\{Y<X\}\). Let \(V=\bigcup_{i=1}^K(A_i\times B_i)\), with arbitrary measurable sides. Write \(\delta=\Pr(T\setminus V)\) for the missed mass and \(e=\Pr(V\setminus T)\) for the excess. For \(0<h<1\),
\[
 e\ \ge\ \frac{(1-h-\delta/h)_+^2}{2K}-h.
 \tag{1}
\]
In particular if \(\delta=0\) then \(e\ge1/(2K)\), attained by the \(K\) ordinary equal-width staircase rectangles. Another form, obtained by optimizing \(h\) in the linearized bound, is
\[
 e\ \ge\ \frac1{2K}-2\sqrt{\frac{(1+1/K)\delta}{K}}
\]
for \(0\le\delta\le1\). The square-root loss here is a stability bound, not claimed sharp.

For the proof, at readout \(x\) let \(\pi_x\) be the conditional law of the row membership set \(\{i:x_{\rm left}\in A_i\}\), and at readout \(y\) let \(\sigma_y\) be the column law. These finite conditional kernels exist as Radon–Nikodym densities, and all comparisons use independent row and column samples. For almost every \(s\in(0,h)\), put
\[
 g(s)=\int_s^1
  \Pr_{P\sim\pi_x,\ Q\sim\sigma_{x-s}}(P\cap Q=\varnothing)\,dx.
\]
The integral of \(g\) over \((0,h)\) is at most \(\delta\). Choose such an \(s\) with \(g(s)\le\delta/h\). At each \(x\in[s,1]\) sample the two membership sets independently and, if they intersect, assign their least common index. Let \(w_i(x)\) be the probability of assigning \(i\). Then \(\sum_i\int w_i=1-s-g(s)\).

Now independently sample at \(x,z\in[s,1]\). If both assignments equal \(i\), the row pattern at \(x\) and column pattern at \(z-s\) intersect. When \(z>x+s\), this is an actual excess position. For \(x<z\) the integral of the probability of equal assignments is exactly \(\frac12\sum_i(\int w_i)^2\) by symmetry. Removing the part \(x<z\le x+s\) costs at most \(s\), since the total same-index probability is at most one. Cauchy's inequality gives (1). This shifted-diagonal argument avoids treating a measure-zero diagonal as covered by hypothesis, and avoids treating conditional membership as deterministic.

For clarity, the exact bound also has a direct diagonal proof. For disjoint membership patterns \(P,Q\), the set of \(x\) where \(\pi_x(P)\) and \(\sigma_x(Q)\) are both positive has measure zero: a positive-measure such set would generate positive missing mass on its strict lower triangle. There are only finitely many pattern pairs. Thus almost every diagonal address can be assigned one of the \(K\) colours with probability one. Integrating the upper triangles of the same-colour squares gives the bound with no shift. It applies even to the unused valuations and units in the arithmetic Haar factors. Weil's construction gives the independent uniform readouts with \(T\) as the actual two-colour sieve union up to null sets, and the balanced staircase is an admissible union of original edge rectangles there.

## Nonuniform split gain

If \(Y\) is uniform but \(X\) has continuous positive nonincreasing density \(f\) on \([0,1]\), arbitrary split rectangles still have sharp asymptotic excess
\[
  \frac{1+o(1)}{2K}\left(\int_0^1\sqrt{f(x)}\,dx\right)^2.
\]
Use the direct diagonal argument (null sets for the readouts and Lebesgue measure coincide). With the resulting colour probabilities \(w_i\), the excess integrates \(f(x)\sum_i w_i(x)w_i(y)\) over \(x<y\). As \(f(x)\ge\sqrt{f(x)f(y)}\) there, symmetry and Cauchy give the lower bound. Equal \(\sqrt f\)-mass bins give the asymptotic upper bound as in Weil's calculation.

In contrast take \(f(x)=2x\). With \(K=2\), the best whole-fibre excess is \(\min_b(1/3-b^2+b^3)=5/27\). Put \(a=2/5,\ b=4/5,\ D=[0,a]\cup[b,1]\). The split cover
\[
 (D\times D)\ \cup\ ([a,1]\times[0,b])
\]
covers the whole triangle except harmless boundary conventions. Its excess is
\[
  1/3-b^2+b^3+(1-2b)a^2+a^3=13/75<5/27.
\]
To see the formula, add the excesses of the individual end intervals, the low-left/high-right crossing cost \(a^2(1-b)\) in the first rectangle, and the self-triangle of the middle interval in the second. The two excess sets are disjoint up to boundaries. This is an explicit split upper bound, not a claim of optimality among split covers for this density.

The nonuniform example can be realized in the same two-colour arithmetic model by replacing the left uniform width \(U\) by \(\sqrt U\). The split sides now use Boolean combinations of marginal multiples unions, not only the earlier positive edge-rectangle gates. They are still logarithmically approximable: take finite periodic approximants to the finitely many sets of multiples by [Davenport–Erdős](https://www.renyi.hu/~p_erdos/1936-04.pdf) and sum the errors under any finite Boolean operations. Null endpoint choices in the upper cover can be included using the corresponding closed threshold events, whose finite approximants have vanishing boundary error because the scalar distribution has no atoms. No natural-density claim is made.

## Finite replay

On an \(N\)-by-\(N\) matrix require the lower triangle **including its diagonal**. The diagonal chooses one colour per site; same-colour sites force one excess position per unordered pair. Thus balanced colour sizes give \(\sum_i n_i(n_i-1)/2\) excess sites and staircase rectangles attain it. The replay exhausts unrestricted rectangular choices through \(N=4\), and separately checks the nonuniform upper bound.

```js
const count=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
let covers=0,cases=0;
for(let N=1;N<=4;N++){
 let T=0;for(let i=0;i<N;i++)for(let j=0;j<=i;j++)T|=1<<(i*N+j);
 const R=[];
 for(let a=1;a<1<<N;a++)for(let b=1;b<1<<N;b++){
  let x=0;for(let i=0;i<N;i++)for(let j=0;j<N;j++)if((a>>i&1)&&(b>>j&1))x|=1<<(i*N+j);
  R.push(x);
 }
 for(let K=1;K<=Math.min(3,N);K++){
  let best=N*N;
  function scan(at,r,u){if(!r){if((u&T)===T){covers++;best=Math.min(best,count(u&~T));}return;}
   for(let i=at;i<R.length;i++)scan(i,r-1,u|R[i]);
  }
  scan(0,K,0);
  const q=Math.floor(N/K),s=N%K;
  if(best!==((K-s)*q*(q-1)+s*q*(q+1))/2)throw Error("finite optimum");
  cases++;
 }
}
const F=(a,b,c)=>c*(b*b-a*a)-(2/3)*(b*b*b-a*a*a);
const split=F(0,2/5,2/5)+((2/5)**2)*(1-4/5)+F(2/5,4/5,4/5)+F(4/5,1,1);
if(Math.abs(split-13/75)>1e-12||!(13/75<5/27))throw Error("weighted split");
console.log({covers,cases});
```

Output: `covers=113003, cases=9`.
