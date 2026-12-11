# Erdős #1192: carry-safe finite models are equivalent to the integer energy target

[Erdős #1192](https://conjectures.io/problems/erdos1192-erdos-1192) asks for an integer asymptotic basis of each fixed order \(r\) whose ordered representation function is bounded in square mean. Ruzsa proved \(r=2\) in [A just basis](https://doi.org/10.1007/BF01302934). The result below reduces the remaining orders to a finite model **without an additional cross-scale correlation condition**. It also gives a sufficient algebraic test for order 3. It does not produce those higher-order finite models.

Write \(E_r(B)=\sum_x (1_B^{*r}(x))^2\), in the ambient additive group. Fix \(r\ge2\) and any dimension \(d\ge1\). These are equivalent:

1. There is an integer asymptotic basis of order \(r\) with \(\sum_{n\le X}(1_A^{*r}(n))^2=O(X)\).
2. For every sufficiently large prime \(p\) there is \(B_p\subseteq(\mathbb Z/p\mathbb Z)^d\) with \(rB_p=(\mathbb Z/p\mathbb Z)^d\) and \(E_r(B_p)=O(p^d)\).

For the implication 2→1 it is enough to have a geometric ladder of sizes \(N=p^d\): successive ratios bounded above and bounded away from 1. Here all constants may depend on the fixed dimensions, order, and ladder but not on \(p\). This also works with composite bases p as groups; primality matters only in the algebraic example below.

## 1. Digit folding compares energy in both directions

For \(g=(g_0,\ldots,g_{d-1})\) use digits \(0\le g_i<p\) and put \(L(g)=\sum_i g_i p^i\), \(N=p^d\). For a tuple of \(r\) integers in \([0,2N)\), let \(s\) be its ordinary sum and \(g\) the coordinatewise sum of its low digit vectors modulo \(p\). If \(S_i\) is the raw column sum and \(c_i=\lfloor S_i/p\rfloor\), then
\[
 s=L(g)+\sum_i c_i p^{i+1}+HN,\qquad 0\le c_i<r,\quad 0\le H\le r,
\]
where \(H\) counts summands in \([N,2N)\). Thus fixed \(g\) admits at most \((r+1)r^d\) values of \(s\). Conversely, in ordinary positional normalization the incoming carries \(b_i\) lie in \(\{0,\ldots,r-1\}\), with \(b_0=0\). The ordinary \(i\)-th output digit is \(g_i+b_i\pmod p\), so fixed \(s\) admits at most \(r^{d-1}\) values of \(g\).

Let \(M_{s,g}\) count tuples with both outputs. For either grouping, squaring a row or column sum costs at most its maximum number of nonzero cells times \(\sum M_{s,g}^2\), by Cauchy–Schwarz. This latter sum is no larger than either marginal energy. In particular lifting a group set to \([0,N)\) increases energy by at most \(r^{d-1}\). Folding an integer set contained in \([0,2N)\) increases it by at most \((r+1)r^d\); deduplicating its digit images cannot increase energy.

A union of \(J\) translates of any finite set has energy at most \(J^{2r}E_r\) of that set. Indeed its indicator is bounded by the sum of the translated indicators, so its representation function is bounded by their convolution power. Parseval and Minkowski identify the \(2r\)-th root of that upper energy with an \(L^{2r}\) Fourier norm, and each translation preserves that norm. The same argument bounds the energy of a union of different sets by the \(2r\)-th power of the sum of the individual \(2r\)-th roots of their energies.

## 2. The two directions

**Integer → group.** Take \(A\cap[0,2N)\) and fold its digit vectors. Its full integer energy is \(O(N)\): all tuple sums are at most \(2rN\) and their multiplicities are bounded by the infinite ones. For any output \(g\), choose an integer representation of \(N+L(g)\), which exists for large \(p\). All its summands belong to the truncation. The raw digit sum is \(g-b\), where \(b=(0,b_1,\ldots,b_{d-1})\) is the incoming carry vector. Enlarge the folded set by all these finitely many translates \(b\), including zero; translating just one summand gives \(g\). The preceding bounds give uniform energy \(O(N)\).

**Group → integer block.** Lift \(B\) to \([0,N)\). Let
\[
 D=(r-1)\sum_{i=0}^{d-1}p^{i+1},\qquad
 W=\{D-\sum_i c_i p^{i+1}:0\le c_i<r\}.
\]
Build \(C=\bigcup_{w\in W}(L(B)+w)\), so \(W\) contains zero. For any \(t=L(g)\) the group representation gives an ordinary sum \(t+\sum c_i p^{i+1}\). Shifting one summand by \(D-\sum c_i p^{i+1}\) gives \(D+t\). Thus \(rC\) contains a full interval \([D,D+N-1]\), and \(E_r(C)=O(N)\), with at most \(r^d\) translates. All entries of \(C\) are \(O(N)\).

**Integer blocks → one infinite basis.** With ladder upper ratio \(K\), replace each \(C\) by \(\bigcup_{j=0}^{J}(C+jN)\) for a fixed \(J=\lceil3rK\rceil\), then translate that entire block by \(N\). The output contains every integer from \(rN+D\) to \(rN+D+(J+1)N-1\). These intervals overlap successive scales because \(D/N\le2(r-1)\), and their left endpoints grow comparably to \(N\). Each input block is bounded below by \(N\) and still has energy \(O(N)\). Only blocks of size parameter \(N\le X\) can contribute to representations of integers at most \(X\), because all summands are nonnegative. The Fourier triangle inequality above and the geometric lower ratio give
\[
 E_r\!\left(\bigcup_{N\le X}\mathrm{block}_N\right)^{1/(2r)}
 \ \ll\ \sum_{N\le X}N^{1/(2r)}\ \ll\ X^{1/(2r)}.
\]
Taking the \(2r\)-th power gives the desired bound. One can choose an appropriate prime ladder by Bertrand's postulate; using e.g. a prime in \((2p,4p)\) already suffices. No averaging over block translations is needed once the finite blocks have uniformly bounded critical energy and comparable interval coverage. This is a different sufficient hypothesis from controlling individual mixed terms in a step-by-step gluing argument.

## 3. Near-cover suffices, and a cubic test

If \(rB\) misses at most \(O(p^{d-\eta})\) outputs for fixed \(\eta>0\), take a fixed number \(l>d/\eta\) of independent uniform translates of \(rB\). Their expected number of common holes is \(p^d[O(p^{-\eta})]^l=o(1)\). Some choices cover. Including zero and the corresponding shifts in the input bank lets us translate just one summand; the energy remains \(O(p^d)\). If the holes lie in a hypersurface of degree \(D_0\) in characteristic greater than \(D_0\), this repair is deterministic: choose a direction where the leading homogeneous part is nonzero. Each line in that direction meets the hypersurface at most \(D_0\) times, so \(D_0+1\) successive shifts suffice.

For \(d=r\), an affine-invertible copy of the moment curve has \(E_r\le r!p^r\) for \(p>r\), by Newton identities: each output comes from one multiset, and hence has at most \(r!\) ordered representations. A fixed menu of copies retains critical energy by the Fourier norm inequality. **For \(r=3\), it would therefore suffice to give three affine-invertible cubic charts over the rationals whose mixed sum map has a rational right inverse on a nonempty open set.** Reduction modulo sufficiently large primes would cover all but a hypersurface; the finite repair above and the two carry lifts would finish that order. This is a sufficient test, not a requirement on every solution.

The first tempting chart, two copies of \(M(x)=(x,x^2,x^3)\) and one of \(-M(x)\), fails that test. Given the first output \(s=a+b-c\), set \(u=a-s\), \(v=b-s\). For the second and third outputs \(t,w\) one has
\[
 t-s^2=-2uv,\qquad w-3st+2s^3=-3uv(u+v).
\]
For \(t\ne s^2\) this fixes \(P=uv\ne0\) and varies \(u+v\) through exactly \((p-1+\#\{u:u^2=P\})/2\) values, by the involution \(u\mapsto P/u\). Thus one mixed sign chart loses about half the fiber, not just a hypersurface; the degree-two obstruction is real. At \(t=s^2\) the third output is forced. This is separate from the earlier [vertical moment-curve translate obstruction](https://github.com/eliottcassidy2000/math/commit/b5f3b9a4f4a5411f11d6f202df78f521734223f5).

For comparison, order 2 really does pass a rational matching test: `(x,x²)+(y,−y²)` is invertible on the open set with first coordinate nonzero, since its second coordinate is `(x+y)(x−y)`. One horizontal translation repairs the missing vertical line. This gives a small sanity check on the criterion, not a new priority claim for Ruzsa's theorem.

Archive prompts: [the July autocorrelation assembly](https://github.com/eliottcassidy2000/math/commit/c2039ca2735f2325e8aa54ddde3d8b5ca9bad030) suggested bounding the family norm before expanding mixed terms; [the July killer-offset construction](https://github.com/eliottcassidy2000/math/commit/818221eed823e92c9bf1a38a3759b14e9c9bb06d) suggested adding the correction to exactly one summand; [Pollock's cubic moment slices](https://github.com/eliottcassidy2000/math/commit/e94901efa1862b1d3183d134d3c562e8d29e0a67) suggested fixing the first two rows to expose the precise last-coordinate obstruction.

## Replay

The finite tests check the carry/energy inequalities, the forward interval repair, and the signed-cubic fiber count. The small axis examples in the carry test verify coverage only; they are not critical-energy constructions at order 3.

```js
const eq=(x,y)=>{if(x!==y)throw Error(x+" != "+y)};
const rg=n=>Array.from({length:n},(_,i)=>i);
const mod=(x,p)=>(x%p+p)%p;
function vec(x,p,d){let a=[];for(let i=0;i<d;i++){a.push(x%p);x=Math.floor(x/p)}return a}
const enc=(v,p)=>v.reduceRight((a,x)=>a*p+x,0);
function add(x,y,p,d){const a=vec(x,p,d),b=vec(y,p,d);return enc(a.map((z,i)=>(z+b[i])%p),p)}
function dist(A,r,p,d,cyclic){
 let m=new Map([[0,1]]);
 for(let j=0;j<r;j++){const z=new Map();
  for(const x of A)for(const [y,c] of m){const t=cyclic?add(x,y,p,d):x+y;z.set(t,(z.get(t)||0)+c)}
  m=z;
 }
 return m;
}
const E=m=>[...m.values()].reduce((s,c)=>s+c*c,0);
const unique=s=>[...new Set(s)];
let tested=0;
for(const p of [2,3,5,7])for(const d of [1,2,3])for(const r of [2,3,4]){
 const N=p**d,A=unique([0,...rg(N).filter(x=>(x*x+11*x+3)%(p+2)===1),2*N-1]);
 const I=E(dist(A,r,p,d,false)),G=E(dist(A.map(x=>x%N),r,p,d,true));
 if(I>r**(d-1)*G||G>(r+1)*r**d*I)throw Error("energy comparison");tested++;
 const B=unique(rg(d).flatMap(i=>rg(p).map(x=>x*p**i)));
 if(r>=d){
  const W=rg(r**d).map(x=>enc(vec(x,r,d),p)*p);
  const max=W.at(-1),C=unique(W.flatMap(w=>B.map(b=>b+w))), sums=dist(C,r,p,d,false);
  for(let x=0;x<N;x++)if(!sums.has(max+x))throw Error("forward carry repair");
 }
 // Reverse carry correction from the trivial interval family.
 const V=rg(r**(d-1)).map(x=>enc(vec(x,r,d-1),p)*p);
 const inv=unique(V.flatMap(v=>rg(N).map(x=>add(x,v,p,d))));
 eq(dist(inv,r,p,d,true).size,N);
}
for(const p of [5,7,11,13,17,19,23,29,31]){
 const bins=new Map();
 for(let a=0;a<p;a++)for(let b=0;b<p;b++)for(let c=0;c<p;c++){
  const s=mod(a+b-c,p), t=mod(a*a+b*b-c*c,p), w=mod(a**3+b**3-c**3,p);
  const u=mod(a-s,p),v=mod(b-s,p);
  eq(mod(t-s*s+2*u*v,p),0);
  eq(mod(w-3*s*t+2*s**3+3*u*v*(u+v),p),0);
  const key=s*p+t;if(!bins.has(key))bins.set(key,new Set());bins.get(key).add(w);
 }
 for(let s=0;s<p;s++)for(let t=0;t<p;t++){
  const P=mod((s*s-t)*((p+1)/2),p), got=bins.get(s*p+t).size;
  eq(got,P===0?1:(p-1+rg(p).filter(x=>x*x%p===P).length)/2);
 }
}
console.log(tested+" carry/energy grids and 9 complete signed-cubic censuses passed.");
```
