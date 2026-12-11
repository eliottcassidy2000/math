# Both first nonzero Pollock quotients attain the sharp radius in disjoint exact banks

2026-12-11. **Proved.** The sharp sum-minus-one radius
\[
 R=\sqrt m/2+m^{1/4}/4+3D/(8\sqrt m)+O(m^{1/12})
\]
is attained by the **opposite** mismatch \(v=+1/4\), on \(\gg X^{1/6}\) distinct exact targets in each sufficiently large \([X,2X]\), in the same full CRT bank. These targets are disjoint from [the previously constructed \(v=-1/4\) targets](https://github.com/eliottcassidy2000/math/commit/d4c876a5dbe824a0685e2512f70ced2c8d56812d), even for the extended radius windows of those constructions. For narrow windows, the separation also follows from a residue-independent exact tangent comparison. This distinguishes the two **constructed banks**; it does not say a target cannot have a different witness with either mismatch, and does not prove [Pollock](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

## 1. An explicit positive mismatch, not a formal sign reversal

Write \(T(i)=(i^3-i)/6\), \(N=5T(m)+mD/2\). For integer parameters \(a,k,l\), take
\[
 h=-a-\tfrac14,\quad b=2a-\tfrac12,\quad j=-2a-\tfrac12+l,\quad
 n=16a^2+\tfrac12-2ak-(8a-1)l.
\]
Set
\[
 \begin{split}
 D&=40a^2-8a+k(8a^2+1)-ak^2+[4a(1-k)+4]l-2l^2,\\
 W-n^2&=28a^2+a-\tfrac14-(4a+1)l+l^2,\qquad
 m=W-D+1 .
 \end{split}
\]
The two cross-pair centers are \(-1/2,-2a\), with radii \(x=(n-j)/2,\ y=(n+j)/2\), and the singleton is \(4a\). With \(A_2,B_3\) their offset moments, direct expansion gives \(\sum r_i=-1,\ m+D-A_2=-a,\ B_3+1=-3ma\), hence exact representation with \(u=-a,\ v=u-h=1/4\). The first radius is half-integral, the second integral, so all offsets are integers. This is not mere reflection: reflecting the old offsets would change their sum and hence the cubic relation at the nominal center.

One derivation from the [general mismatch identity](https://github.com/eliottcassidy2000/math/commit/3e622f5dd7660b32dc87d7da56498bb827ba1468) is to set \(n=-4bj+e\). For \(v=1/4\), \((h+1/4)D=hF(h)+(e n+j^2+b^2+20h^2+10h+5/4)/4\). Taking \(e=3/2-l-2ak\) cancels the constant obstruction at \(a=0\) and gives the displayed polynomial. The small singleton has \(h=-a-1/4\); the other four offsets have magnitude \(\sim n/2\), so none could supply the \(h=u\) singleton either. No re-pairing puts this witness onto the zero-mismatch rail.

Take \(3.2a^{2/3}\le k\le3.8a^{2/3}\) and \(2\le l\le c a^{4\theta}\), \(1/12\le\theta<1/4\), with \(c>0\) fixed and small. Then \(n\sim16a^2,\ m\sim n^2,\ D\sim8a^2k\), and \(D/m^{2/3}\) lies strictly inside \((1/2,1)\) uniformly. All five indices are positive, and the only potential equal outer offsets in this window would be the tie at \(l=1\), already removed. The largest absolute offset is \(R=y+2a=n/2+a-1/4+l/2\). We have \(n-\sqrt m=D/(2\sqrt m)+O(1)\),
\[
 m^{1/4}/4=a-k/16-l/4+O(1+(k+l)^2/a),\qquad
 D/\sqrt m=k/2+O(1+(k+l)^2/a).
\]
Thus the desired radius formula holds with \(O(m^\theta)\) error; \(\theta=1/12\) gives the two-term sharp correction attainability.

## 2. Full CRT and exact target count

Put \(K=49\cdot121\cdot19\cdot23\cdot47,\ L=192K\). The following \((a,k,l)\) rows give \(D\equiv220\bmod L\) and \(m\equiv1704860323\bmod24K\) (in the 64-column use only \(m\bmod8\)):
\[
 \begin{array}{c|rrrrrrr}
 p&64&3&49&121&19&23&47\\ \hline
 a&6&2&7&66&16&16&34\\
 k&12&2&45&22&11&15&33\\
 l&0&1&0&0&0&1&1
 \end{array}
\]
In particular \((a,k,l)\equiv(16892796998,8391604364,8269484608)\bmod L\). The necessity of changing the rows is real: the alternative constant-radius perturbation \(b=2a+1/2,\ j=-2a-3/2+l,\ e=3/2-l-2ak\) passes no full-bank pair modulo 3 by the 27-case check; it is not used for the theorem. For the successful table direct substitution uses \(\lfloor n\rfloor=16a^2-2ak-(8a-1)l\), so \(W\) is an integer polynomial.

For a sufficiently narrow fixed relative-width band of \(a\asymp X^{1/12}\), \(N\sim(5/6)16^6a^{12}\) lies in \([X,2X]\). The count of \((a,k,l)\) is \(\gg_\theta X^{5/36+\theta/3}\). For uniqueness, center shells first recover \(m,D\) and \(W\). Since \(W-n^2\sim28a^2\sim(7/4)n\), the half-integral square decoder \(n=\lfloor\sqrt W\rfloor-1/2\) works. Put \(Q=W-n^2=j^2+24a^2-a-1/2\). When two choices survive, let \(\Delta=a'-a\), \(J=j'-j\). With \(l,l'\ll a^{4\theta}\), equality of \(Q\) first yields \(a'\asymp a\), then \(|\Delta|+|J|=O(l+l'+1)\). The leading term of the difference of \(Q\) is \(4a(12\Delta-J)\). For \(\theta<1/8\), or \(\theta=1/8\) with \(c\) sufficiently small, its integer coefficient must vanish: the remaining terms are \(O((l+l'+1)^2)\). Substituting \(J=12\Delta\) leaves \(\Delta(168\Delta-13+24l)=0\); its nonzero alternative is impossible modulo 24. Thus the parametrization is injective in these strips. For wider \(\theta<1/4\), the fixed binary norm
\[
 96Q+49=(48a-1)^2+6(4j)^2
\]
gives \(O_\epsilon(a^\epsilon)\) fibers (count quadratic ideals as in the previous paper). Once \(a,j\) are fixed, \(l,k\) are determined. This proves the sharp \(X^{1/6}\) population and the wider \(X^{5/36+\theta/3-\epsilon}\) tradeoff, with no loss for \(\theta\le1/8\).

## 3. The two signed banks do not overlap

If a target belongs to both constructions, recover the shared \(m,D,W,n\) and hence \(Q=W-n^2\). In the positive bank \(4Q\equiv23\bmod64\), from \(a\equiv6,l\equiv0\bmod64\) and the displayed polynomial. In the previous negative bank \(4Q=112a^2+108a+23+4((4a+3)l+l^2)\equiv7\bmod64\), since \(a\equiv4,l\equiv0\bmod64\). So the actual two constructed banks are disjoint throughout their stated windows.

There is also a narrow-strip certificate not using those CRT rows. Compare the negative-branch marks \(a,j_-=2a+3/2+l_-\) to the positive-branch marks \(a+\Delta,\ |j_+|=j_-+J\). Equality of \(Q\) has leading term \(a(48\Delta+4J-22)\), with error \(O((l_-+l_++1)^2)\) by the same closeness bound. For widths \(o(\sqrt a)\) (or sufficiently small multiples), this would force the displayed integer coefficient to vanish; it is \(2\bmod4\). Thus no narrow-strip collision can occur even before fixing either residue table.

### What the marked dictionary retains

Fix the spine by sorting the five offsets, and retain the singleton and the two matching edges. The marked radii and relative centers determine the half-integral square read and its residual \(Q\). The residue of \(4Q\) separates the constructed signs despite their identical leading radius and same target CRT progression. An unmarked transitive tournament has none of that data.

* [July canonical even-branch clearance](https://github.com/eliottcassidy2000/math/commit/bd9be5333ee0394dcef56bd980d0d8bd06e5c4a6) motivated stating the modular obstruction only for the actual chosen branch, not for all Pollock witnesses.
* [September paired unit branches](https://github.com/eliottcassidy2000/math/commit/35904c8c159059e5a431f6772208fc34889f8851) retain a genuine sign in the two inverse systems rather than joining them after forgetting the parity mark. Here changing the mismatch sign requires a new integer chart and new CRT rows, not a formal relabeling.
* [October signed collector sheets](https://github.com/eliottcassidy2000/math/commit/3ea65b33d044eb28be55aab999266dc4d5f48a14) suggested testing whether the two outputs retain a common lift. Above the two sheets have the same ordinary radius law but a genuinely distinct surviving arithmetic read. No Collatz, LRC or unmarked tournament consequence is inferred.

## Exact replay

Checks the positive-sheet residue table, exact distinct summands, sign-sensitive mismatch, radius residual and half-integral inverse in both narrow-width regimes.

```js
const ok=(v,m)=>{if(!v)throw Error(m)};
const K=49n*121n*19n*23n*47n,L=192n*K,M=24n*K;
const rows=[[64n,6n,12n,0n],[3n,2n,2n,1n],[49n,7n,45n,0n],[121n,66n,22n,0n],[19n,16n,11n,0n],[23n,16n,15n,1n],[47n,34n,33n,1n]];
const mod=(x,p)=>(x%p+p)%p;
function output(a,k,l){
 const n2=32n*a*a+1n-4n*a*k-2n*(8n*a-1n)*l;
 const D=40n*a*a-8n*a+k*(8n*a*a+1n)-a*k*k+(4n*a*(1n-k)+4n)*l-2n*l*l;
 const w4=n2*n2+112n*a*a+4n*a-1n+4n*(-(4n*a+1n)*l+l*l);
 ok(w4%4n===0n,'W integrality');const W=w4/4n,m=W-D+1n;return {n2,D,W,m};
}
for(const [p,a,k,l] of rows){const {D,m}=output(a,k,l);ok(!mod(D-220n,p)&&!mod(m-1704860323n,p===64n?8n:p),'CRT row');}
function crt(i){let x=0n,B=1n;for(const row of rows){const p=row[0];while(mod(x-row[i],p))x+=B;B*=p;}ok(B===L,'modulus');return x;}
const [a0,k0,l0]=[crt(1),crt(2),crt(3)],lift=(v,r)=>v+mod(r-v,L);
function root(n,k){let a=0n,b=1n<<BigInt(Math.ceil(n.toString(2).length/Number(k))+1);while(b-a>1n){const x=(a+b)/2n;if(x**k<=n)a=x;else b=x;}return a;}
const T=x=>(x*x*x-x)/6n;
let checked=0,second=0;const seen=new Set();
for(let pow=62n;pow<=99n;pow++)for(let i=1n;i<=6n;i++)for(let t=0n;t<5n;t++)for(const exp of [2n,3n]){
 const a=lift(10n**pow+i*L,a0), k=lift((32n+t)*root(a*a,3n)/10n,k0),l=lift(root(a,exp)/100n+t*L,l0);
 const {n2,D,W,m}=output(a,k,l),j2=-4n*a-1n+2n*l;
 const o=[-2n+n2-j2,-2n-n2+j2,-8n*a+n2+j2,-8n*a-n2-j2,16n*a];
 ok(o.every(x=>x%4n===0n),'integer offsets');const r=o.map(x=>x/4n);
 ok(new Set(r).size===5&&r.every(x=>m+x>=2n),'positive distinct');
 ok(D>0n&&8n*D**3n>m*m&&D**3n<m*m&&!mod(m-1704860323n,M)&&!mod(D-220n,L),'bank shell');
 const B3=r.reduce((s,x)=>s+x*x*x,0n),A2=r.reduce((s,x)=>s+x*x,0n);
 ok(B3+1n===-3n*m*a&&m+D-A2===-a&&r.reduce((s,x)=>s+x,0n)===-1n,'opposite cubic quotient');
 const N=5n*T(m)+m*D/2n;
 ok(r.reduce((s,x)=>s+T(m+x),0n)===N,'actual witness');
 ok(r.every(x=>(-1n-x)!==-4n*a)&&(-1n-r[4])===-4n*a-1n,'outside zero mismatch under every pairing');
 ok(2n*root(W,2n)-1n===n2,'half-integral square decoder');
 const R=-r[3];
 ok(r.every(v=>-R<=v&&v<=R),'radius');
 if(exp===3n){const H=root(m,2n),F=root(m,4n),e=root(m,12n);const residual=8n*(2n*R-H-F/2n)*H-6n*D;
  ok(-100n*e*H<=residual&&residual<=100n*e*H,'sharp radius residual');second++;}
 ok(!seen.has(N),'distinct targets');seen.add(N);checked++;
}
console.log({checked,second,a0:String(a0),k0:String(k0),l0:String(l0)});
```
