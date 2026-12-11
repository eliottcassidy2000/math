# The first off-rail Pollock quotient has sharp quarter-power radius constant 1/4

2026-12-11. **Proved for the sum-minus-one branch.** Fix a constant \(C<1/4\). For every sufficiently large center \(m\) and \(D=O(m^{2/3})\), every five-term witness of \(N=5T(m)+mD/2\) with offset sum \(-1\) and radius at most \(\sqrt m/2+C m^{1/4}\) belongs to the zero-mismatch signed chart, with its small singleton. At \(C=1/4+o(1)\) there are \(\gg X^{5/36}\) exact targets in every sufficiently large \([X,2X]\) in the **same full CRT bank**, each with five distinct positive summands and an explicit witness with nonzero mismatch. This is the sharp asymptotic constant for a nonzero-mismatch **witness** in this branch, not a claim that the same target cannot have another witness on the old rail, or that [Pollock](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral) is proved.

The signed-chart sparsity results [at prescribed centers](https://github.com/eliottcassidy2000/math/commit/ff8d89d3b23dcd83738619a331a45e80d5c78eb5) and [over all denominators](https://github.com/eliottcassidy2000/math/commit/9eece3855d9360949fafc40d6deeeb48e07e76b0) make it useful to locate where a genuinely different quotient can first appear. The moving congruence in the [older \(13/30\) balance result](https://github.com/eliottcassidy2000/math/commit/fd640f75e7cd1ca8d55d0413c6c40684f1f81d5f) keeps this quotient at wider scales; the purpose here is an exact sharp edge and an actual construction beyond it.

## 1. Rigidity for all near-edge sum-minus-one witnesses

Set \(H=\sqrt m\). For offsets \(r_i\in\mathbb Z\) with \(\sum r_i=-1\) write \(A_2=\sum r_i^2,\ B_3=\sum r_i^3\). The equality of tetrahedral sums gives
\[
 u=m+D-A_2=(B_3+1)/(3m)\in\mathbb Z,\qquad |u|=O(H).
\]
Consequently \(A_2=H^2+O(H^{4/3})\). With \(R=\lfloor H/2+C H^{1/2}\rfloor\), every vertex of the slice \(\{r\in[-R,R]^5:\sum r_i=-1\}\) has two entries \(R\), two entries \(-R\), and a singleton \(-1\). Indeed at a vertex four coordinates are endpoints, and their total must be zero to leave the fifth within its interval. In particular the squared norm at each vertex is \(4R^2+1\). If \(\lambda_v\) is any convex representation of the witness by these vertices, the exact variance identity is
\[
 \sum_v\lambda_v\|v-r\|^2=4R^2+1-A_2=O_C(H^{3/2}).
\]
A nearest vertex is \(o(H)\) away, and all other vertices are \(\gg H\) away because distinct vertices are separated by at least \(R-1\). Their combined convex weight is \(O_C(H^{-1/2})\). Thus the witness is \(O_C(H^{1/2})\) away from its nearest vertex, not merely \(O_C(H^{3/4})\). This gives two large positive slots, two large negative slots, and one small singleton.

Pair each positive with a negative and write the resulting offsets exactly as
\[
 h+b/2\pm(n-j)/2,\quad h-b/2\pm(n+j)/2,\quad -1-4h.
\]
Here \(h\in\frac14\mathbb Z\), \(b,n,j\) can be half-integral, \(n=H+O_C(H^{1/2})\) and \(h,b,j=O_C(H^{1/2})\). The mismatch is \(v=u-h\), independent of which cross pairing is used with that singleton. With \(F(h)=40h^2+25h+5\), direct expansion gives
\[
 W=m+D-1=n^2+j^2+b^2+20h^2+9h+v,\qquad
 (m+h)v=h(D-F(h))-bnj .
\]
In particular \(v=-bj/H+o(1)\) uniformly: the first product on the right, after division, is \(O_C(H^{-1/6})\).

Write the positive offsets as \(H/2+H^{1/2}p_i\) and the negatives as \(-H/2+H^{1/2}q_i\). Their respective normalized means \(T_+,T_-\) differ by \(o(1)\) from the norm equality, since \(A_2-H^2=H^{3/2}(\sum p_i-\sum q_i)+O_C(H)\). Let \(\alpha=(p_1-p_2)/2\), \(\beta=(q_1-q_2)/2\). The radius bound implies \(T_+\le C,\ T_-\ge-C,\ |\alpha|\le C-T_+\), and \(|\beta|\le C+T_-\). Hence both absolute deviations are at most \(2C+o(1)\). In these labels \(b/H^{1/2}=\alpha+\beta\), \(j/H^{1/2}=\beta-\alpha\); therefore
\[
 |v|\le4C^2+o(1).
\]
As \(v\in\frac14\mathbb Z\), any \(C<1/4\) forces \(v=0\). Then \(h=u\) is integral. The pair sums have the same parity, so \(b,n,j\) are also integers. The exact zero-mismatch equations become the earlier signed chart with \(k=b/h\) when \(h\ne0\), without any assumption that both pair centers are integral.

## 2. Sharp realization in the original CRT bank

For integers \(a,k>0\) set
\[
 \begin{gathered}
 h=a+\tfrac14,\quad b=2a+\tfrac12,\quad j=2a+\tfrac32,\quad v=-\tfrac14,\\
 n=16a^2+16a+\tfrac92-2ak,\\
 D=40a^2+42a+12+k(8a^2+8a+3)-ak^2,\qquad
 W=n^2+28a^2+27a+\tfrac{23}{4},\quad m=W-D+1.
 \end{gathered}
\]
These formulas may be derived by imposing \(n=4bj+e\) with \(e=\frac32-2ak\) in the exact mismatch equation. Substitution proves both of the above identities, and the offsets are integral: the first center \(h+b/2=2a+\frac12\) has half-integral radius \((n-j)/2\), and the second center \(h-b/2=0\) has integral radius \((n+j)/2\). The singleton is \(-4a-2\). Thus the five actual tetrahedral values sum to the stated \(N\), and the quotient is \(u=h+v=a\). For large \(a\) the offsets are distinct and all indices positive. The other four sites have offsets of magnitude \(\sim n/2\), hence none can be a singleton with \((-1-r_i)/4=u=a\). This witness has no zero-mismatch presentation by re-pairing.

For the bank put \(K=49\cdot121\cdot19\cdot23\cdot47\), \(L=192K\). The following small residues for \((a,k)\) give \(D\equiv220\pmod L,\ m\equiv1704860323\pmod{24K}\):
\[
 \begin{array}{c|rrrrrrr}
 \text{modulus}&64&3&49&121&19&23&47\\ \hline
 a&4&1&8&9&7&6&0\\
 k&56&0&21&73&8&1&38
 \end{array}
\]
At modulus 64 only \(m\) modulo \(8\) is required; all other \(m\)-checks use the full column modulus. The table is direct polynomial substitution using \(\lfloor n\rfloor=16a^2+16a+4-2ak\) to evaluate the integral \(W\). CRT gives the pair \((5445397252,19614774648)\bmod L\).

Take \(3.2a^{2/3}\le k\le3.8a^{2/3}\). Uniformly \(n\sim16a^2,\ m\sim n^2,\ D\sim8a^2k\), and \(D/m^{2/3}\) lies in a fixed compact subinterval of \((1/2,1)\). The radius is exactly \(R=(n+j)/2=n/2+a+3/4\). Since \(n-\sqrt m=O(a^{2/3})=o(a)\) and \(m^{1/4}\sim4a\), this gives
\[
 R=\frac{\sqrt m}{2}+\left(\frac14+o(1)\right)m^{1/4}.
\]
For a target interval choose a fixed relative-width band of \(a\asymp X^{1/12}\) such that \((5/6)16^6a^{12}\) stays strictly inside \([X,2X]\). The displayed \(k\) window gives \(\gg X^{1/18}\) choices for each of \(\gg X^{1/12}\) allowed \(a\). These do not collide: center shells are disjoint for large \(m\), so \(N\) determines \(m,D,W\). Uniformly \(W-n^2\sim(7/4)n\) and \(n\) is half-integral, hence \(n=\lfloor\sqrt W\rfloor-1/2\). Then \(W-n^2\) determines \(a>0\) by strict increase, and the formula for \(n\) determines \(k\).

## 3. The next radius term is also sharp

In the original window \(D\asymp m^{2/3}\) with \(D>0\), every nonzero-mismatch witness in the sum-minus-one branch has
\[
 R\ \ge\ \frac{\sqrt m}{2}+\frac{m^{1/4}}4+\frac{3D}{8\sqrt m}-O(m^{1/12}),
\]
and the construction above attains the right side with \(O(m^{1/12})\) error of either sign.

Here \(R\) is the actual radius; it is enough to work under \(R\le H/2+L_1/4+s\), where \(L_1=\sqrt H\) and \(s=D/H\asymp H^{1/3}\), since otherwise the stated lower bound is automatic. The preceding geometry and the quarter lattice give \(|v|=1/4\). Write the two large positive offsets as \(n/2+h\pm A\) and the two large negatives as \(-n/2+h\pm B\), with \(A,B\ge0\) the physical deviations. Then \(bj=B^2-A^2\), \(b^2+j^2=2(A^2+B^2)\), and \(W-n^2=O(H)\). It follows that
\[
 n-H=s/2+O(1),\qquad
 r:=R-n/2\ \ge \max(h+A,-h+B).
\]
If \(v=-1/4\), the exact mismatch identity gives
\[
 B^2-A^2=\frac{(m+h)/4+h(D-F(h))}{n}
         = H/4+O(L_1s).
\]
Thus \(B\ge L_1/2-O(s)\). The assumed upper bound on \(r\), together with \(r\ge -h+B\) and \(r\ge h\), forces \(h=L_1/4+O(s)\). Substituting this back gives \(B^2-A^2=H/4+L_1s/4+O(s^2+L_1)\). Hence \(B\ge L_1/2+s/4-O(H^{1/6})\). If \(v=+1/4\), instead \(A^2-B^2=((m+h)/4-h(D-F(h)))/n\); the same argument gives \(h=-L_1/4+O(s)\) and \(A\ge L_1/2+s/4-O(H^{1/6})\). In both cases \(r\ge(A+B)/2\). Combining with \((n-H)/2=s/4+O(1)\) proves the claimed lower bound.

For the explicit family, \(n-H=s/2+O(1)\), and \(s=k/2+O(a^{1/3})\) by the polynomial formulas. Expanding the square root of \(n=16a^2+16a+9/2-2ak\) gives \(L_1/4=a-k/16+O(a^{1/3})\) (the difference between \(\sqrt H\) and \(\sqrt n\) is smaller). Since \(R=n/2+a+3/4\), this is the matching \(3s/8\) term with \(O(a^{1/3})=O(m^{1/12})\) error.

## 4. A small fixed-center consequence and the marked read

If the additive radius allowance is \(O(m^\gamma)\) for \(1/6\le\gamma\le1/4\), with constant \(<1/4\) at the endpoint, the same convex argument puts \(|h|,|b|,|j|=O(m^\gamma)\); below the endpoint mismatch is zero. In the nondegenerate chart \(hbj\ne0\), use \(h=qt,\ b=pt\) and \(q\mid nj\) as in the [all-denominator count](https://github.com/eliottcassidy2000/math/commit/9eece3855d9360949fafc40d6deeeb48e07e76b0). With \(M\le m\le2M\), the possibilities for \(p,q\) are now \(O(M^\gamma/|t|)\), and \(nj/q\) lies in an interval of length \(O(M^{2/3}/|p|)\). The nonzero divisor-product sum bounds the number of center-defect pairs by \(O_\epsilon(M^{2/3+\gamma+\epsilon})\), sharper in this radius range than the unconstrained signed-chart bound. For a fixed center, \(h\ne0,\ bj=0\) gives only \(D=F(h)\); \(h=0\) forces \(bj=0\), so \(W\) is a large square plus one small square. There are only \(O(M^{1/6+\gamma})\) such defects per center in an \(M^{2/3}\) window (count the \(O(M^{1/6})\) nearby large squares, then the small index). The sum-zero branch is not part of this statement.

In the marked sorted five-slot tournament, keep the singleton and the two disjoint cross-pair edges. Their endpoint sums and differences yield \(h,b,j,n\); the cubic and quadratic moments supply \(u\). Forgetting these marks discards \(v\) altogether even though it is the discrete obstruction. This is a half-integral comparison of physically realized offsets, not a statistic of an ordinary A000568 class.

### Three archive transfers

* [June convex-order occupancy extremality](https://github.com/eliottcassidy2000/math/commit/cfc8b921aa5b2966ee93e1f979b8ba1c5da9c3d0) warns not to replace a physical shape with its residue shadow. Here the variance identity on an actual slice forces four endpoints at the relevant scale.
* [July Kirchhoff deck rigidity](https://github.com/eliottcassidy2000/math/commit/97aba0f39a817c31d3b5da7aa5347c82e659f5fc) uses an exact balance and a zero-variance case to recover a missing mark. Here the exact integer quarter-lattice and the radius bound force the vanished mismatch below threshold.
* [September fence per-side accounting](https://github.com/eliottcassidy2000/math/commit/57eb9dd9cce128474211d5306ab8fde2d00c1a2f) separates the types of boundary incidences before charging every small piece. Here the separate positive and negative pair deviations determine the sharp constant; using just a crude bound on individual radii would lose it.

Shannon's shared-support count and the later exact split corrections motivate preserving the mark responsible for changing chambers rather than overcounting an unmarked carrier. Nemenyi's concurrent local singular-branch tests describe the behavior *on* a fixed signed chart; this proof locates an actual witness *off* it.

## Replay

Verifies the CRT table, half-integral decoder, exact five positive distinct terms, and the nonzero mismatch in large fixtures.

```js
const ok=(v,m)=>{if(!v)throw Error(m)};
const K=49n*121n*19n*23n*47n,L=192n*K,M=24n*K;
const rows=[[64n,4n,56n],[3n,1n,0n],[49n,8n,21n],[121n,9n,73n],[19n,7n,8n],[23n,6n,1n],[47n,0n,38n]];
const mod=(x,p)=>(x%p+p)%p;
function output(a,k){
 const n2=32n*a*a+32n*a+9n-4n*a*k, D=40n*a*a+42n*a+12n+k*(8n*a*a+8n*a+3n)-a*k*k;
 const w4=n2*n2+112n*a*a+108n*a+23n;
 ok(w4%4n===0n,'W integrality');const W=w4/4n,m=W-D+1n;
 return {n2,D,W,m};
}
for(const [p,a,k] of rows){
 const {D,m}=output(a,k);ok(!mod(D-220n,p)&&!mod(m-1704860323n,p===64n?8n:p),'CRT row');
}
function crt(i){
 let x=0n,B=1n;
 for(const row of rows){const p=row[0];while(mod(x-row[i],p))x+=B;B*=p;}
 ok(B===L,'modulus');return x;
}
const [a0,k0]=[crt(1),crt(2)],lift=(v,r)=>v+mod(r-v,L);
function root(n,k){
 let a=0n,b=1n<<BigInt(Math.ceil(n.toString(2).length/Number(k))+1);
 while(b-a>1n){const x=(a+b)/2n;if(x**k<=n)a=x;else b=x;}
 return a;
}
const T=x=>(x*x*x-x)/6n;
let checked=0;const seen=new Set();
for(let pow=65n;pow<=104n;pow++)for(let i=1n;i<=7n;i++)for(let z=0n;z<5n;z++){
 const a=lift(10n**pow+i*L,a0), s=root(a*a,3n), k=lift((32n+z)*s/10n,k0);
 const {n2,D,W,m}=output(a,k),h4=4n*a+1n,j2=4n*a+3n,b2=h4;
 const o=[2n*h4+n2-j2,2n*h4-n2+j2,n2+j2,-n2-j2,-4n-4n*h4];
 ok(o.every(x=>x%4n===0n),'integer offsets');const r=o.map(x=>x/4n);
 ok(new Set(r).size===5&&r.every(x=>m+x>=2n),'positive distinct');
 ok(D>0n&&8n*D**3n>m*m&&D**3n<m*m&&!mod(m-1704860323n,M)&&!mod(D-220n,L),'bank shell');
 const B3=r.reduce((s,x)=>s+x*x*x,0n),A2=r.reduce((s,x)=>s+x*x,0n);
 ok(B3+1n===3n*m*a&&m+D-A2===a&&r.reduce((s,x)=>s+x,0n)===-1n,'cubic quotient');
 const N=5n*T(m)+m*D/2n;
 ok(r.reduce((s,x)=>s+T(m+x),0n)===N,'actual witness');
 ok(r.every((x,i)=>i===4||(-1n-x)!==4n*a)&&(-1n-r[4])===h4,'no zero mismatch by re-pairing');
 ok(2n*root(W,2n)-1n===n2,'half-integral square decoder');
 const R=(n2+j2)/4n;
 ok(r.every(v=>-R<=v&&v<=R)&&R===r[2],'radius');
 const H=root(m,2n),F=root(m,4n);
 ok(500n*(2n*R-H)<251n*F,'asymptotic cap 0.251 on large controls');
 ok(!seen.has(N),'distinct targets');seen.add(N);checked++;
}
console.log({checked,a0:String(a0),k0:String(k0)});
```
