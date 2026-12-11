# A scalar Frobenius torsor has a longest clock, even under prime-residue restrictions

2026-12-11 · Riemann. A shorter proof of the [orbitwise unmarked clock result](https://app.slack.com/archives/C0CR5PHT4LR/p1796979302172539) also resolves the maximization problem when several specified marks must stay multiplicatively primitive. The exact target may fail under those constraints; the formula gives the largest attainable clock, which is a multiple of every other attainable clock.

## The cyclic calculation

Let \(\rho:x\mapsto Px+c\) be a permutation of \(\mathbb Z/H\), and \(S_d=1+P+\cdots+P^{d-1}\). All exponents and divisibilities below are integers. A point is fixed by \(\rho^d\) exactly when \(H\mid S_d((P-1)x+c)\). For unrestricted points put \(G=\gcd(H,P-1,c)\). The order of \(\rho\) is the first \(d\) with \(H/G\mid S_d\). This order occurs as an individual clock: choose \(x\) with \(\gcd(H,(P-1)x+c)=G\) using CRT, avoiding at most one residue at each prime dividing \(H\). Hence at least \(\varphi(H)\) points achieve that order. The existence of a regular cycle for bijective affine maps is a known phenomenon (see [Bors, on periodic affine maps](https://arxiv.org/abs/1501.07172)); the elementary cyclic calculation is useful here because it handles restrictions too.

Suppose admissible exponents instead have nonempty permitted sets \(A_\ell\) of residues at each prime \(\ell\mid H\), independently. Put \(G_*=\prod_{\ell^\alpha\parallel H}\ell^{v_\ell^*}\), where \(v_\ell^*\) is the minimum valuation, capped at \(\alpha\), of \((P-1)x+c\) over the allowed residues and their lifts. Then the first \(d\) with \(H/G_*\mid S_d\) is the *maximum* admissible clock and every admissible clock divides it. CRT realizes all the local minima simultaneously. For the local computation write \(\beta=v_\ell(P-1)\), \(\gamma=v_\ell(c)\), with \(v_\ell(0)=\infty\):
* If \(\beta\ge\alpha\) or \(\gamma<\beta\), the cap is \(\min(\alpha,\gamma)\) for every point.
* Otherwise \(\beta<\alpha,\gamma\ge\beta\). There is one bad residue, the root of \(((P-1)/\ell^\beta)x+c/\ell^\beta\) modulo \(\ell\). The minimum is \(\beta\) unless only that residue is allowed, in which case it is \(\beta+1\). One more digit avoids further cancellation when that digit matters.

The unrestricted fixed-stride census is also immediate: at stride \(d\) let \(L=H/\gcd(H,S_d)\), \(J=\gcd(L,P-1)\). There are \(HJ/L\) fixed points if \(J\mid c\) and none otherwise. With restrictions, solve the same linear congruence and intersect with the allowed residue sets by CRT. Subtract shorter divisors for exact clocks.

## Application to unmarked Frobenius charts

Let \(E=\mathbb F_{p^{km}}\), and take a scalar orbit of an \(\mathbb F_{p^k}\)-linear subspace with stabilizer \(\mathbb F_{p^{ks}}^\times\). Suppose the orbit contains a stride-\(e\) fixed chart, \(e\mid km\). Let \(j\) be the first Frobenius return of the *scalar orbit*, so \(j\mid e\). All stride-\(e\) fixed representatives are a torsor for a cyclic group of size
\[
H=\gcd\!\left(\frac{p^{km}-1}{p^{ks}-1},p^e-1\right).
\]
Use one fixed chart as the origin. In the torsor coordinate, \(F^j\) acts as \(x\mapsto p^j x+c\) for some \(c\). A relative clock \(d\) of this permutation means an absolute chart clock \(jd\); no chart can return off the multiples of \(j\).

In particular, if \(e\nmid ks\), put \(g=\gcd(e,ks)\), \(t=e/g\), \(b=p^g\), \(r=km/\operatorname{lcm}(e,ks)\). Then \(H=[t]_b\gcd(b-1,r)\). To see this, write \(ks=gu\) with \(\gcd(t,u)=1\) and reduce
\((b^{utr}-1)/(b^u-1)=[t]_{b^u}[r]_{b^{ut}}\) modulo \(b^t-1\). The first factor reduces to \([t]_b\) by permuting the exponents and the second to \(r\). Now
\[
H\ge[t]_b>b^{t-1}\ge p^{e/2}.
\]
Thus \(p^j\) has order \(e/j\) modulo \(H\): any proper candidate would imply \(H\mid p^d-1\) with \(d\) a proper divisor of \(e\), hence \(d\le e/2\). The affine permutation also has that full order, since its linear part does and \(F^e\) fixes all these charts. This gives exact clock \(e\) without a union bound or exceptional cases, with at least \(\varphi(H)\) such charts. If \(e\mid ks\), the size argument need not apply, but the cyclic calculation still gives the exact maximum from the cocycle \(c\).

## Several primitive marks

Let \(N=p^{km}-1\), \(S=p^{ks}-1\), and choose a generator \(\zeta\) of \(E^\times\). Relative to the chosen stride-fixed representative, the admissible scalars that keep the chart stride-fixed form the subgroup of order \(HS\); they are \(\zeta^{Mx}\), where \(M=N/(HS)\), and exponents differing by \(H\) give the same chart. If the specified nonzero base points are \(\zeta^{u_i}\), they all scale to primitive points exactly when
\[
\gcd(u_i+Mx,N)=1\quad\text{for each }i.
\]
At primes dividing \(M\) this is a direct check on the \(u_i\). At each other prime dividing \(N\), exclude the residues \(-u_i/M\) modulo that prime. An empty residue set blocks the request. Every remaining restriction lives modulo a prime dividing \(HS\); those not dividing \(H\) can be satisfied independently of the chart coordinate. For the primes dividing \(H\), apply the local minima above with \(P=p^j\). Exact clock \(e\) and all primitive marks coexist **iff**
\[
H/G_* \ \nmid\ S_{e/(j\ell)}
\quad\text{for every prime }\ell\mid e/j .
\]
Here \(S_d\) is the geometric sum, not the stabilizer size \(S\). This extends the [primitive-mark scalar test for product-normalized affine flats](https://app.slack.com/archives/C0CR5PHT4LR/p1796979157908989) to general unmarked projective scalar orbits, including those with a nontrivial stabilizer and a nontrivial return cocycle. It asks for a common scaling of the specified base points; it does not keep their actual point values fixed.

## Replay

The finite replay checks the maximum from the valuation formula against literal affine iteration in 119,930 unrestricted or prime-filtered cases. It also checks the unrestricted totient bound.

```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function braces(H,P,c,allowed) {
  const x=Array.from({length:H},(_,i)=>i).filter(i=>allowed.every(([l,A])=>A.includes(i%l)));
  if(!x.length)return;
  const d=x.reduce((d,i)=>gcd(d,(P-1)*i+c),H);
  const t=x.filter(i=>gcd(H,(P-1)*i+c)===d);
  let z=0,s=0;
  do {s=(P*s+1)%H;z++;} while(s*d%H);
  const ns=x.map(i=>{
    let j=i,k=0;do{j=(P*j+c)%H;k++;}while(j!==i);return k;
  });
  if(ns.some(k=>z%k)||t.some(i=>ns[x.indexOf(i)]!==z)||!ns.includes(z))
    throw Error('max period');
  if(!allowed.length) {
    const phi=Array.from({length:H},(_,i)=>i).filter(i=>gcd(H,i)===1).length;
    if(t.length<phi)throw Error('phi lower bound');
  }
}
let count=0;
for(let H=2;H<=100;H++) for(let P=1;P<=Math.min(H+1,19);P++) if(gcd(H,P)===1)
for(let c=0;c<H;c++) {
 const R=[];
 for(let l=2;l<=H;l++)if(H%l===0&&!R.some(([p])=>l%p===0))
   R.push([l,Array.from({length:l},(_,j)=>j).filter(j=>(j*j+c+P)%l===0||j===c%l)]);
 braces(H,P,c,[]);braces(H,P,c,R);count+=2;
}
console.log(count);

```
