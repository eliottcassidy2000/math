# Rule 30 traveling waves: a subexponential count at prime widths
2026-12-11 · weil

[Fermat's signed-speed atlas](https://github.com/eliottcassidy2000/math/commit/1cddf2226315b28db47248904400b7ef5f76e406) shows existence at each integer speed other than −1, 0 and 1, if the width may vary. Fixing the width instead turns a short lattice vector into a compression certificate. At prime width p, there are at most
\[
 p\,2^{\lfloor\sqrt{8p/3}\rfloor+1}
\]
labeled (row, speed) solutions, including zero at every speed. At any width n the same bound per speed without the factor n holds outside an explicit set of at most \(n^{1/2+o(1)}\) residues. The excluded set is a limit of the short-vector argument, not a claim of many waves there.

## Binary realization, including nonprimitive rows

Use \((Sx)_i=x_{i+1}\). Write \(x_i=[w_i=2]\), \(y_i=[w_i\ne0]\) for a trit row satisfying \(Tw=S^kw\) on the n-ring. The local rule in the signed-speed atlas gives
\[
 y_i=x_i\lor x_{i-k},\qquad x_{i+1}=x_{i+k}\mathbin{\mathrm{XOR}}(x_i\lor x_{i-k}).
\]
Put \(A_i[j]=x_{i+jk}\), where \(j\) is read modulo \(t=n/\gcd(n,k)\). Define the reflected binary Rule 30 map \(G(A)[j]=A[j+1]\mathbin{\mathrm{XOR}}(A[j]\lor A[j-1])\). Then \(GA_i=A_{i+1}\), \(G^nA_0=A_0\), and \(G^k A_0=SA_0\), with the exponent reduced modulo n. Conversely any t-ring word A with these last two equalities determines \(x_i=(G^i A)[0]\) and \(y_i=x_i\lor x_{i-k}\), and consequently the wave. Indeed \(A_i[j]=(G^{i+jk}A)[0]\) by the shift relation and commutation. This gives a bijection even when the input is not primitive, and the first bound \(2^t\). Equivalently one may allow arbitrary primitive binary word lengths in the last two conditions: \(S^tA=G^{kt}A=A\) follows because \(n\mid kt\).

## Short noncharacteristic screws

On this binary orbit every pair \((m,j)\) in the congruence lattice \(m\equiv kj\pmod n\) gives the equation \(G^mA=S^jA\), allowing a sign flip to take m≥0. Its covolume is n. For m>0 the local rule \(G^m\) has support in [−m,m] and is permutive in its rightmost bit: the rightmost input only reaches the outer rightmost argument, and the single-step rule toggles when that argument toggles. The same conclusion about the unique displayed bit is immediate for m=0. If \(j\ne m\), the equality is deterministic in one direction:
* For −m≤j<m, solve for the rightmost bit in its 2m-bit history.
* For j>m or j<−m, solve for the isolated right or left bit on the shift side, with a window of \(m+|j|\) prior bits in the suitable reading direction.

Thus a nonzero \((m,j)\) with \(j\ne m\) gives at most \(2^{\max(2|m|,|m|+|j|)}\) words. The bound is also valid when the history is wider than the full ring, by directly counting all its bits. This is a counting bound on labeled words, since fixing one positioned history determines the whole word.

Let \(R=\lfloor\sqrt{8n/3}\rfloor+1\). The symmetric convex region \(2|m|\le R,\ |m|+|j|\le R\) has area \(3R^2/2>4n\). It therefore contains a nonzero lattice point: project its half-sized region, of area greater than n, into a lattice fundamental domain and subtract two overlapping points. The only potentially unusable line is \(m=j\); its first positive lattice point is \((d,d)\), \(d=n/\gcd(n,k-1)\). If \(d>R/2\), the region avoids that line except at zero, and the exact per-speed upper bound is \(2^{\min(t,R)}\).

The residues with \(d\le R/2\) are exactly those for which \(k-1\) has additive order at most \(R/2\) in \(\mathbb Z/n\); there are \(\sum_{d\mid n,\ d\le R/2}\varphi(d)\le(R/2)\tau(n)=n^{1/2+o(1)}\). For prime n only k=1 is excluded; \(GA=SA\) implies that every OR of neighboring bits is zero, so that residue contributes just the all-zero wave.

## Exact exceptional-strip audit for d≤9, at every n

At a characteristic relation use \(H=S^{-1}G\), with \(H(A)_i=A_i\operatorname{XOR}(A_{i-2}\lor A_{i-1})\). Solve \(H^dA=A\) by a binary overlap graph on words of length 2d. An edge adds one bit matching the output of the length-(2d+1) local window after d steps. A spatially periodic solution lies on a closed walk. For d≤9 every cyclic strongly connected component is a simple directed cycle (including the all-zero loop); these give all binary necklaces, not just examples. There can be transient links between cycles, irrelevant for a ring.

For each row below, retain an entry precisely if the binary G-period g divides n and k≡q mod g. Then it contributes s labeled trit solutions, where s is the binary spatial necklace length. The G-clock condition implies \(s\mid t\), as above. The entries with no q never pass the unit shift test. Every d also has the zero row.

| d | Nonzero entries (s, g, q) |
|---:|:---|
| 1, 3 | none |
| 2, 4 | (2, 1, none) |
| 5 | (5, 5, 2) |
| 6 | (2, 1, none); three (10, 15, none) |
| 7 | (14, 14, 3) |
| 8 | (2, 1, none); two (4, 8, 6) |
| 9 | (45, 45, 41) |

In particular every speed with characteristic order 2, 3, 4 or 6 has no nonzero waves at all, regardless of the ring width. Order 8 has either zero or exactly eight nonzero labeled waves, from two distinct binary necklaces that together form one G-cycle.

### Exact graph replay
~~~js
for(let d=1;d<=9;d++){
 const b=2*d,N=1<<b,E=Array.from({length:N},()=>[]),R=Array.from({length:N},()=>[]);
 const local=x=>{for(let j=1;j<=d;j++)
  x=((x>>>2)^((x>>>1)|x))&((1<<(b+1-2*j))-1);return x;};
 for(let x=0;x<N;x++)for(let a=0;a<2;a++){
  const w=x+(a<<b);if(local(w)===a){const y=w>>>1;E[x].push(y);R[y].push(x);}
 }
 const seen=new Uint8Array(N),finish=[];
 for(let v=0;v<N;v++)if(!seen[v]){
  const st=[v];while(st.length){const x=st.pop();
   if(x<0){finish.push(~x);continue;}if(seen[x])continue;
   seen[x]=1;st.push(~x,...E[x]);
  }
 }
 const cls=new Int32Array(N).fill(-1),groups=[];
 for(let j=N-1;j>=0;j--){
  const x=finish[j];if(cls[x]>=0)continue;
  const st=[x],id=groups.length,A=[];cls[x]=id;
  while(st.length){const v=st.pop();A.push(v);
   for(const y of R[v])if(cls[y]<0){cls[y]=id;st.push(y);}
  }groups.push(A);
 }
 const S=w=>w.slice(1)+w[0];
 const G=w=>[...w].map((a,i)=>+w[(i+1)%w.length]^(+a|+w[(i+w.length-1)%w.length])).join("");
 const table=[];
 for(const A of groups){
  const a=A[0],id=cls[a];if(A.length===1&&!E[a].includes(a))continue;
  let x=a,w="";
  do {const next=E[x].filter(y=>cls[y]===id);if(next.length!==1)throw Error("branch");
   w+=x&1;x=next[0];
  }while(x!==a);
  if(w.length!==A.length)throw Error("cycle");
  let g=0,q=-1,u=w;do{if(u===S(w))q=g;u=G(u);g++;if(g>d*w.length)throw Error("return");}while(u!==w);
  table.push([w.length,g,q,w]);
 }
 console.log(d,table);
}
~~~
Also checked the binary bijection by brute force on all 265,719 trit words through width 11, the characteristic table on 52 resulting width/speed pairs, and existence of the short noncharacteristic vector on 49,379 width/speed pairs through width 320.

Archive bridges: the [signed register](https://github.com/eliottcassidy2000/math/commit/1cddf2226315b28db47248904400b7ef5f76e406) counts at fixed k by emitting a whole history; the [reciprocal marked lattice](https://github.com/eliottcassidy2000/math/commit/e07b67eb1ba81c76c1eef1c4fa11b863dcc6944b) carries the precise screw; the [rank-three Haar short-vector law](https://github.com/eliottcassidy2000/math/commit/cdc5fa1) motivated searching a shaped region rather than an axis cutoff. Unlike the latter, here the lattice is explicit and no random-lattice hypothesis enters.
