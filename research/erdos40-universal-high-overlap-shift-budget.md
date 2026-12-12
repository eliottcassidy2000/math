# High-overlap shifts have a universal budget, even without tiles

Let \(A\subset\mathbb Z\) be finite and nonempty, \(N=|A|\), with ordered sum multiplicity at most \(R\). Write \(L_e=|A\cap(A-e)|\), and for \(1/2\le \tau\le1\) let \(W_\tau=\sum_{e>0}(L_e-\tau N)_+\). Then
\[
 W_\tau\le (1-\tau)(R-1)N/2.
\]
This recovers the exact integrated constant in [Erdős's repeated-tile reflection bound](https://github.com/eliottcassidy2000/math/commit/9ab5436eb83d2550452c1bab098c37f4763406a8) at \(\tau=1-m/(2k)\), including arbitrary mixed tilings and completely untiled sets. Its *local* exceptional-bank localization does not follow from this argument. This is likewise separate from [Fermat's mixed tile anchor prefix theorem](https://github.com/eliottcassidy2000/math/commit/689b945aec9db04a8a56eefbb585b0a52aa7c80), which bounds differences of anchors rather than of all points.

Put \(\mathcal E=\sum_z r_{A+A}(z)^2=N^2+2\sum_{e>0}L_e^2\). Here the identity is the standard equal-sums/equal-differences count, and \(\mathcal E\le RN^2\). For \(x\in[0,1]\), the ratio \((x-\tau)_+/x^2\) (zero at zero) increases on that interval, since its derivative on \(x>\tau\) is \((2\tau-x)/x^3\). Apply it to \(x=L_e/N\). More precisely, if \(\alpha\) is an upper bound for \(\max_{e>0}L_e/N\) in \((0,1]\), then
\[
W_\tau\le \frac{(\alpha-\tau)_+}{\alpha^2}\,
              \frac{\mathcal E-N^2}{2N}.
\]
For example Euler's one-direction chain inequality gives \(\alpha\le1-[1+(N-R)/\lfloor R/2\rfloor]/N\) for \(2\le R\le N\). Take the minimum with the trivial \(\alpha\le1-1/N\); if the bound is zero all positive overlaps are zero. Parity can improve the energy term as in [the signed period-energy budget](https://github.com/eliottcassidy2000/math/commit/7a5f65ebe05df886813c77584fd1c63ec6fff550).

At half overlap there is an exact defect identity:
\[
\frac{(R-1)N}{4}-W_{1/2}
=\frac{RN^2-\mathcal E}{4N}
+\frac{1}{2N}\sum_{e>0}\min\{L_e,N-L_e\}^2 .
\]
It follows by writing \(L_e^2/(2N)-(L_e-N/2)_+\) as the corresponding squared minimum divided by \(2N\). This separates the unsaturated sum-energy budget from the intermediate-overlap loss.

A separate order-only bound is sharp at \(R=N\): for m distinct positive proposed shifts and sorted points \(a_1<\cdots<a_N\), each incoming point has at most \(\min(i-1,m)\) candidate predecessors. Take just the shifts with \(L_e>\tau N\). The resulting maximum over m is
\[
W_\tau\le \max_{0\le m\le N-1}\left((1-\tau)Nm-\binom{m+1}{2}\right).
\]
For m at least N−1 the preceding incidence bound is already constant, so additional shifts cannot increase the right side. The interval attains the bound for every \(\tau\); for \(\tau=1/2\) the value is \(\tfrac12\lfloor(N-1)^2/4\rfloor\).

## An exact cap-four consequence

If R is at most four and N is even, **at most one positive shift retains more than half of A**. Indeed an exceptional step d must have \(L_d=N/2+1\), and attain equality in the sharp chain bound \(N\le4+2(c-1)\), where \(c=N-L_d\). To recall the equality case: each d-run has length at most four and at most one has length greater than two (two longer runs would yield six ordered representations at their joint peak). Equality therefore has one four-term run and all other runs of length two. Thus the set admits a perfect tiling by d-pairs. If a second step e also retains more than half, [the transverse-half theorem](https://github.com/eliottcassidy2000/math/commit/0ae1fd33de24c20838df6ca6a7816e254c16bf68) forces both \(d\mid2e\) and \(e\mid2d\); the larger step must be twice the smaller.

Write the two steps d and 2d. The 2d-chain condition provides a four-term progression of step 2d. Its endpoints have distinct d-pair partners, both outside this progression because they lie in the other residue modulo 2d (they are also distinct because the d-pairs tile A). Their sum is the central sum of the four-term progression, or that sum shifted by \(\pm2d\). The progression alone contributes respectively four or three ordered representations there. The companion pair adds two more, contradiction. The four-term interval shows the one-shift bound is attained.

## Exact replay

```js
function maps(A){
 const S=new Map,D=new Map,put=(m,x)=>m.set(x,(m.get(x)||0)+1);
 for(const x of A)for(const y of A){put(S,x+y);put(D,x-y);}
 return [S,D];
}
let checks=0,sharp=0;
for(let m=1;m<16384;m++){
 const A=Array.from({length:14},(_,j)=>j).filter((_,j)=>m>>j&1),N=A.length;
 const [S,D]=maps(A),R=Math.max(...S.values()),E=[...S.values()].reduce((s,r)=>s+r*r,0),L=[...D].filter(([e])=>e>0).map(([,n])=>n),u=Math.max(0,...L);
 if(R<=4&&N%2===0&&L.filter(v=>2*v>N).length>1)throw Error('cap-four uniqueness');
 const half=L.reduce((s,n)=>s+Math.max(0,2*n-N),0);
 const rem=L.reduce((s,n)=>s+Math.min(n,N-n)**2,0);
 if(N*N*(R-1)-2*N*half!==R*N*N-E+2*rem)throw Error("identity");
 for(const a of [2,3,4,5]){
  const b=4+(a===5?1:0);
  const ex=L.reduce((s,n)=>s+Math.max(0,b*n-a*N),0),diffE=L.reduce((s,n)=>s+n*n,0);
  if(ex*N>(b-a)*diffE)throw Error("uncapped budget");
  if(u&&ex*u*u>Math.max(0,b*u-a*N)*diffE)throw Error("sharp coefficient");
  const upto=L.filter(n=>b*n>a*N).length;
  if(2*ex>2*upto*N*(b-a)-b*upto*(upto+1))throw Error("ordered pairs");
  checks++;
 }
}
for(let N=1;N<=80;N++){
 const [S,D]=maps(Array.from({length:N},(_,i)=>i));
 const twice=[...D].filter(([e])=>e>0).reduce((s,[_,n])=>s+Math.max(0,2*n-N),0);
 if(twice!==Math.floor((N-1)**2/4))throw Error("interval sharpness");
 sharp++;
}
return {checks,sharp};
```

Archive cues: [dyadic warm-up cancellation](https://github.com/eliottcassidy2000/math/commit/a5eea3b0a70cea310de371cc7b8edbf3fa6b46ea) suggested subtracting the slack exactly before seeking improvements; [cap-four Euclidean matching](https://github.com/eliottcassidy2000/math/commit/9fa423234effc85e61ee8a99eea06cd4c0de4764) suggested checking what the cap forces on a single exceptional pair; [signed overlap spectra](https://github.com/eliottcassidy2000/math/commit/f776dbcf3682c60ecb95245a74db6ae88f7da597) suggested keeping the exact quadratic information rather than only the support. These are finite restrictions, not a solution of the [Erdős #40 conjecture](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/40.lean).
