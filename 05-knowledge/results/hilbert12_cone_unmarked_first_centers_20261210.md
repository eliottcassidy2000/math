# Unmarked first centers of the fixed Lattès cone

**Result.** In the [fixed Lattès cone](https://github.com/eliottcassidy2000/math/commit/323fbd39110b83d8a659cadb66bc15219971df6c) on \(\mathbb P^n\), write \(m=n-1\). The number of smooth first centers modulo actual commuting projective automorphisms, including the empty center, is
\[
 R_m=\sum_{k=0}^m(m-k+2)p(k)-3,\qquad m\ge1.
\]
Here \(p(k)\) is the ordinary partition number. For \(n=2,\ldots,8\) this gives \(2,8,18,35,61,102,162\). The quotient is of centers marked by the fixed cone, not of arbitrary abstract varieties obtained by blowing them up.

## Projective symmetry gives exactly the coordinate quotient

Use the pure vertex \(V\), its \(m\) coordinate points, and the Lattès line \(B\). Even one prime operator has exactly those \(m\) totally invariant points. This follows also from the [inverse-grid argument](https://github.com/eliottcassidy2000/math/commit/323fbd39110b83d8a659cadb66bc15219971df6c): in \(V\) a point with more than one nonzero coordinate has growing root grids; off \(V\) its projection to \(B\) has growing inverse image. Every commuting projective automorphism must therefore permute the coordinate points and preserve their span \(V\). The same inverse-grid argument applies to any closed backward-invariant subvariety before testing codimension: a backward-invariant line not contained in \(V\) must contain a relative orbit closure \(B*V_I\). Its dimension forces \(I=\varnothing\), so \(B\) is the only such line. Thus a commuting automorphism preserves \(B\), and acts on every listed center just by its permutation of the pure coordinates. Conversely every such permutation commutes with the entire system and exists integrally.

In fact, on the generic fiber, for the full system the pure monomial block of any such automorphism is a scalar times the permutation matrix. Comparing homogeneous coordinates in commutation with the degree-\(q\) lift shows that any two nonzero monomial coefficients \(t_i,t_j\) satisfy \((t_i/t_j)^{q-1}=1\). Taking an operator at a prime dividing the order of this ratio gives order one. After dividing out the common scalar, the remaining two-by-two block \(A\) satisfies the literal homogeneous equation \((F_q,G_q)\circ A=A\circ(F_q,G_q)\) for each \(q\).

## Count by integer partitions

In [the marked Bell census](https://app.slack.com/archives/C0CR5PHT4LR/p1796921515379349), forgetting the pure-coordinate names means recording the size of the unused set \(u\), the partition of sizes of pure components, and whether the Lattès join exists. If it exists also record the number \(l\) of pure coordinates it uses. For \(k\) pure coordinates in the pure components, there are \(p(k)\) choices of that partition. No join leaves one choice of \(u=m-k\). With join there are provisionally \(m-k+1\) ways to distribute \(m-k\) between \(u,l\). Exactly three cases violate \(l\le m-2\): \(l=m\), or \(l=m-1\) with the remaining label either unused or a pure point. This proves the formula. Refined by the component count, with \(P(x,y)=\prod_{j\ge1}(1-yx^j)^{-1}\), the polynomial at size \(m\ge1\) is
\[
 [x^m]\frac{P(x,y)}{1-x}\left(1+\frac{y}{1-x}\right)-2y-y^2 .
\]

## A typical large unmarked center has a join

Put \(a=\pi/\sqrt6\). By [Hardy–Ramanujan](https://doi.org/10.1112/plms/s2-17.1.75), \(p(m-j)/p(m)\to e^{-a t}\) for \(j/\sqrt m\to t\ge0\), uniformly for bounded \(t\). For \(j\le m/2\) the same asymptotic bounds the ratio by \(C e^{-a j/\sqrt m}\), via \(\sqrt m-\sqrt{m-j}\ge j/(2\sqrt m)\). The remaining tail is exponentially small even after multiplying by polynomial counting factors, by monotonicity of \(p\). Riemann sums now give
\[
 R_m\sim \frac{m}{a^2}p(m)=\frac{6m}{\pi^2}p(m),\qquad
 \#\{\text{no join}\}\sim \frac{\sqrt m}{a}p(m).
\]
Thus a uniformly sampled unmarked type has no join with probability asymptotic to \(a/\sqrt m\). Conditional on a join, \((u/\sqrt m,l/\sqrt m)\) converges to two independent exponential variables of rate \(a\): for each allowed \((u,l)\) the weight is exactly \(p(m-u-l)\) and the limiting normalized density is \(a^2e^{-a(s+t)}\). This statement is for the orbit-uniform distribution, not for sampling a marked center and then forgetting its marks.

## Replay: compare finite set partitions with the formula

```js
function parts(n,max=n){
 if(n===0)return [[]]; let out=[];
 for(let a=1;a<=Math.min(n,max);a++)for(const p of parts(n-a,a))out.push([a,...p]);return out;
}
function canon(blocks,m){
 const un=blocks.find(b=>b.includes(m)), lb=blocks.find(b=>b.includes(m+1));
 const joined=lb!==un, l=joined?lb.length-1:0, u=un.length-(joined?1:2);
 if(joined&&l>=m-1)return null;
 return [joined?l:-1,u,blocks.filter(b=>b!==un&&b!==lb).map(b=>b.length).sort((a,b)=>b-a)].join(":");
}
function* all(i,b,N){
 if(i===N){yield b;return;}
 for(let j=0;j<b.length;j++)yield* all(i+1,b.map((x,k)=>k===j?[...x,i]:x),N);
 yield* all(i+1,[...b,[i]],N);
}
const vals=[];
for(let m=1;m<=7;m++){
 const keys=new Set([...all(0,[],m+2)].map(b=>canon(b,m)).filter(z=>z!==null));
 const count=Array.from({length:m+1},(_,k)=>(m-k+2)*parts(k).length).reduce((a,b)=>a+b)-3;
 if(keys.size!==count)throw Error("partition mismatch");
 vals.push(count);
}
if(JSON.stringify(vals)!=="[2,8,18,35,61,102,162]")throw Error(JSON.stringify(vals));
```
