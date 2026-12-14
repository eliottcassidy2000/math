# An F₁₆ projective bank whose Frobenius-stable class has no descended chart over F₁₆

The [Frobenius-coset census](https://github.com/eliottcassidy2000/abstract-structures/blob/bee20fdc922602f497a8fcbe9da146d2be28f73a/cards/marked-ray-escape/frobenius-orbit-census.md) counts projective classes fixed by fourth power. A fixed class need not contain a fixed representative. There is exactly **one obstructed projective class of size 8**, and its size-9 complement, stable under both square and fourth power yet with no representative stable under either. Its setwise semilinear stabilizer is cyclic of order eight, with exact non-split extension
\[
 1\longrightarrow C_2\longrightarrow C_8\longrightarrow C_4\longrightarrow 1.
\]
This is the actual failed descent comparison. One can repair it over \(\mathbb F_{256}\), and that is the smallest extension containing \(\mathbb F_{16}\) over which a coordinate change can produce a representative invariant under square power (or fourth power).

## Exact obstruction on the 17-point line

Use polynomial bit addresses for \(F=\mathbb F_2[z]/(z^4+z+1)\). The representative is
\[
 B=\{0,1,2,3,4,5,8,10\}\subset\mathbb P^1(F).
\]
Its linear stabilizer has order two. A square-Frobenius lift preserving \(B\) is \(T(x)=g(x^2)\), where \(g\) takes the ordered frame \((6,4,12)\) to \((\infty,0,1)\). A homogeneous matrix for \(g\) is
\[
 G=\begin{pmatrix}10&14\\8&5\end{pmatrix}.
\]
Its fourfold semilinear norm is
\[
 G\,G^{(2)}G^{(4)}G^{(8)}=
 J=\begin{pmatrix}7&15\\13&7\end{pmatrix},
 \qquad J^2=I,\quad J\ne I.
\]
Here \({}^{(s)}\) raises entries to \(s\). On \(B\), \(T\) has the explicit cycle
\((0,8,1,3,4,5,10,2)\). Since the stabilizer projects onto the four Galois elements and has linear kernel of order two, it is exactly \(\langle T\rangle\simeq C_8\). Both lifts of square power have order eight; both lifts of fourth power have order four. A representative conjugate to \(B\) and fixed by pure square power would give a lift of order four, and for fourth power one of order two. Neither exists. Its complement has the same stabilizer and obstruction.

## The first repairing extension

Take \(L=\mathbb F_{2^m}\supset F\), so \(4\mid m\). If a projectivity \(P\) over \(L\) made \(P(B)\) invariant under square power, then \(P^{-1}\sigma P\) would stabilize \(B\), where \(\sigma:x\mapsto x^2\). The linear component is defined over \(F\), because it sends three distinct \(F\)-points to three distinct \(F\)-points. Its restriction to the \(F\)-line is therefore one of the order-eight lifts above. It has order dividing \(m\), so \(8\mid m\). The same argument for fourth power uses order four and \(m/2\), giving the identical condition.

At \(m=8\) the matrix-semilinear operator \(v\mapsto Gv^{(2)}\) on \(L^2\) has eighth power literally \(I\) by the norm display. It admits a basis of fixed vectors, hence its induced projective action is conjugate to pure square power. One elementary proof of the fixed basis: the trace \(v\mapsto\sum_{j=0}^{7}T^j(v)\) has fixed values. For any nonzero \(v\), some trace of \(tv\) is nonzero, since in a coordinate where \(v\ne0\) the polynomial in \(t\) is nonzero of degree at most \(128<256\). If fixed vectors only spanned a proper subspace, repeat this argument in the semilinear quotient; the quotient trace is the image of a trace upstairs, contradicting that span. This supplies the required two-vector basis. Compare the [classical semilinear form of Lang's theorem](https://doi.org/10.1017/S0017089500020164) for the general descent framework. Thus there is a representative over the larger \(L\)-line invariant as a set under square power, also fourth power. Individual points need not be \(F_2\)-points: it is the reduced divisor that is invariant.

## Census: fixed orbit vs. orbit with an invariant representative

The counts at small sizes are as follows; complement handles the other sizes.

| Size | Fixed class, square | Has square-invariant chart | Fixed class, fourth | Has fourth-invariant chart |
|---:|---:|---:|---:|---:|
| 0–3 (each) | 1 | 1 | 1 | 1 |
| 4 | 1 | 1 | 3 | 3 |
| 5 | 2 | 2 | 4 | 4 |
| 6 | 2 | 2 | 4 | 4 |
| 7 | 2 | 2 | 6 | 6 |
| 8 | 3 | 2 | 7 | 6 |

The replay below constructs all linear actions by their ordered-frame maps and visits each projective subset orbit just once. It checks both columns separately, not by averaging fixed subsets for a twisted coset.

```js
const I=16,V=Array.from({length:17},(_,i)=>i),A=[];
function mul(a,b){let r=0;for(;b;b>>=1){if(b&1)r^=a;a<<=1;if(a&16)a^=19}return r}
function pow(a,k){let r=1;for(;k;k>>=1,a=mul(a,a))if(k&1)r=mul(r,a);return r}
const D=(a,b)=>a===b?0:a===I||b===I?1:a^b;
for(const a of V)for(const b of V)if(a!==b)for(const c of V)if(a!==c&&b!==c)
 A.push(V.map(x=>x===a?I:mul(mul(D(x,b),D(c,a)),pow(mul(D(x,a),D(c,b)),14))));
const F=[2,4].map(e=>V.map(x=>x===I?I:pow(x,e)));
function act(s,t){
 let y=0;
 for(;s;){const b=s&-s;s^=b;y|=1<<t[31-Math.clz32(b)]}
 return y;
}
const seen=new Uint8Array(1<<17), tab=Array.from({length:18},()=>[0,0,0,0]),bad=[[],[]];
for(let s=0;s<seen.length;s++)if(!seen[s]){
 const B=new Set(A.map(t=>act(s,t)));
 for(const x of B)seen[x]=1;
 const k=V.filter(i=>s>>i&1).length;
 F.forEach((f,i)=>{
  const stable=B.has(act(s,f)),trivial=[...B].some(x=>act(x,f)===x);
  tab[k][2*i]+=+stable;tab[k][2*i+1]+=+trivial;
  if(stable&&!trivial)bad[i].push([k,s,B.size]);
 });
}
if(tab.slice(0,9).map(x=>x.join()).join(";")!==
 "1,1,1,1;1,1,1,1;1,1,1,1;1,1,1,1;1,1,3,3;2,2,4,4;2,2,4,4;2,2,6,6;3,2,7,6")
 throw Error("wrong census");
if(bad.some(B=>B.length!==2||B[0].join()!=="8,1343,2040"))
 throw Error("wrong obstruction");
```

This is a concrete finite descent obstruction, not a claim about an absolute shtuka. Three archive moves are relevant: the [Farey dart square](https://github.com/eliottcassidy2000/math/blob/e4f480fa1088714a08994d95f7f9facc52509c3a/research/chanpak_farey_darts_projective_gluing_20261213.md) requires one common set of edge labels to close a loop; the [marked Tate comparison](https://github.com/eliottcassidy2000/math/blob/e4f480fa1088714a08994d95f7f9facc52509c3a/05-knowledge/results/kaczynski_tate_primitive_transport_median_pants_20261212.md) keeps the integral excess instead of only a rational isomorphism; the [Collatz survivor-packet transport](https://github.com/eliottcassidy2000/math/blob/e4f480fa1088714a08994d95f7f9facc52509c3a/05-knowledge/results/collatz_survivor_packets_20261015e.md) separates a valid local transition from its residual invoice. Here the corresponding residual is the explicit involution \(J\), lost if one records only that Frobenius fixes the projective class.
