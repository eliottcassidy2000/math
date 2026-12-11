# A fixed-center Pollock obstruction at the sharp nonzero-mismatch radius

**Proved.** Fix the signed mismatch v=±s/4 with s a fixed positive integer, positive constants c<C, and a fixed radius allowance K. For every sufficiently large integer center m, among integer defects c m^(2/3)≤D≤C m^(2/3), the number of targets

    N = 5T(m)+mD/2,       T(x)=(x³−x)/6,

having a sum-minus-one witness of that mismatch with radius at most

    sqrt(m)/2 + sqrt(s) m^(1/4)/4 + 3D/(8sqrt(m)) + K m^(1/12)

is **O_ε(m^(1/12+ε))**, even counting distinct sorted witnesses rather than just defects. In an arbitrary defect interval of length W, the nonzero-norm part has O_ε((1+W/m^(7/12))m^ε) witnesses. This is a barrier for all witnesses at the stated radius and mismatch, not only for the previously constructed signed rails. Wider witnesses, other index sums or mismatches and the full [Pollock conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral) are not ruled out.

## 1. The extremal tangent is a discrete coordinate

Use the [fixed-mismatch sharp-radius estimate](https://github.com/eliottcassidy2000/math/commit/e1a21fd023fd54c9929cec701eb457b357f426aa) with H=sqrt(m), S=D/H, and a0=sqrt(s)m^(1/4)/4. In its notation the two positive and two negative offsets have means h+n/2 and h−n/2, and within-group half-differences A,B≥0; the fifth offset is −1−4h. Put λ=+1 for v=−s/4 and λ=−1 for v=+s/4. Let g=λh, and let (a,b)=(A,B) if λ=+1, (B,A) otherwise. The radius inequalities in the new notation are R−n/2≥max(g+a,−g+b). The first two moment estimates give n−H=S/2+O(1) and b²−a²=sH/4+a0 S+O(S²+sqrt(H)), as in the signed proof. Taking a square root and using the sharp-radius upper bound gives b≥2a0+S/4−O(m^(1/12)). Also a+b≤2(R−n/2)≤2a0+S/4+O(m^(1/12)). The two radius inequalities then imply

    a=O(m^(1/12)),  b=2a0+S/4+O(m^(1/12)),
    g=a0+S/8+O(m^(1/12)),   z:=b−2g=O(m^(1/12)).

In particular g−a0 is bounded above and below by positive constants times m^(1/6) uniformly in the prescribed bank. This last positivity uses c>0.

## 2. Exact completion before taking residues

Eliminate D from the quadratic identity W=m+D−1=n²+2(A²+B²)+20h²+9h+v and (m+h)v=h(D−40h²−25h−5)+n(A²−B²). After putting the larger half-difference on the b side, the result is

    g n²+(a²−b²)n+2g(a²+b²) = m(g−s/4)+g(20g²+16λg+4).

The derivative in the direction (Δn,Δb)=(2,1) vanishes identically at b=2g when a=0. So keep q=n−2b, not n itself. Substituting b=2g+z gives the factorization

    (n+2g)(a²−z²) = F_m(g,q),
    F_m(g,q) = m(g−s/4)+4g(2g+λ)²−g(q+2g)².                 (1)

There is no truncated expansion in this identity. g is on the quarter-integer lattice, q,a,z on the half-integer lattice. The positive n+2g is an integer, the sum of the two positive offsets or the negated sum of the negatives, according to the side. Since n+2g≈sqrt(m), (1) gives |F_m|=O(m^(2/3)).

Define the real tangent address

    ξ(g)=sqrt(m(1−s/(4g))+4(2g+λ)²)−2g.

Here q+2g and the square root are positive and ≍sqrt(m). Factoring their difference of squares in F_m gives

    |q−ξ(g)|=O(m^(−1/12)).

Moreover, uniformly in the whole relevant g interval,

    ξ′(g)=sH/(8g²)−2+O(m^(−1/4)) ≍ −m^(−1/12).

Indeed the radicand is m+O(m^(3/4)), its derivative is ms/(4g²)+16(2g+λ), and sH/(8a0²)=2 exactly. Since g−a0≈m^(1/6), the leading derivative is negative of the stated size. Thus the interval of possible ξ values has length O(m^(1/12)); for each half-integral q only O(1) quarter-integral g can lie within O(m^(−1/12)) of its read. In a defect interval of length W the g interval shrinks to O(1+W/sqrt(m)+m^(1/12)), giving O(1+W/m^(7/12)) possible (g,q) pairs. This is a thin lattice strip, not a count of all points in a rectangular box.

## 3. Factor the actual integer or keep its zero fiber separate

If F_m≠0, n+2g divides 4F_m because 4(a²−z²) is integral. There are O_ε(m^ε) possibilities, each determining n,b,z and then a≥0 uniquely. D follows from the quadratic identity. This proves the nonzero-norm assertion including its interval version.

If F_m=0, the norm difference gives a=|z|, not a divisor bound. Set G=4g and P=2(q+2g). Then

    4m(G−s)=G[P²−4(G+2λ)²],   so G | 4sm.

Only O_ε(m^ε) positive G are possible, and for each G at most one q is possible by the proximity bound. There are O(m^(1/12)) admissible z; this is adequate for the full fixed-center estimate. No generic target is inferred from zeros of a congruence.

As a separate count of exceptional centers: on m∈[M,2M], a zero norm requires G≈M^(1/4), P≈M^(1/2) and P²≡4(s+2λ)² mod (G−s)/gcd(G−s,s), with at most one m per (G,P). When s+2λ≠0, the root count for that fixed nonzero square is O_(s,ε)(M^ε) per residue period, by prime-power factorization and CRT, so there are O_(s,ε)(M^(1/2+ε)) such centers. When s+2λ=0, the number of roots of zero is at most the square root of the modulus; the corresponding upper bound is O_ε(M^(5/8+ε)). This auxiliary bound does not assert existence at those centers.

## 4. Larger radius allowances below the first-rung scale

The same obstruction persists with substantial slack. Replace the allowance K m^(1/12) by K m^θ for any fixed 1/12≤θ<1/4. At every fixed center and signed mismatch, the number of witnesses is

    O_ε(m^(2θ−1/12+ε)),     1/12 ≤ θ ≤ 1/6,
    O_ε(m^(3θ−1/4+ε)),       1/6 ≤ θ < 1/4.                 (2)

In particular even broadening the radius by a power just below m^(1/4) cannot make this fixed-mismatch branch cover a positive proportion of the m^(2/3) defect bank.

To prove this, write δ=m^θ and L=m^(1/4). The initial geometry for R≤H/2+O(L) still gives n−H=S/2+O(1), and g,a,b=O(L). The mismatch identity reads
b²−a²=s(m+λg)/(4n)+g(D−F(λg))/n, where F(h)=40h²+25h+5. It gives b²−a²=sH/4+gS+O(L) initially and hence b≥2a0−O(S+1). The radius inequalities imply g=a0+O(S+δ). Substituting this back gives b≥2a0+S/4−O(m^(1/12)+δ S/L). Since δ≥m^(1/12) and S/L→0, the radius inequalities now give

    g=a0+S/8+O(δ),      a,z=O(δ).

Consequently |F_m|=O(Hδ²) and |q−ξ(g)|=O(E), where E=m^(2θ−1/4). If θ<1/6, the positive-bank condition still makes ξ′ negative and bounded away from zero on the scale m^(−1/12). For θ≤1/8, the candidate q's lie in O(m^(1/12)) half-integral slots. Each slot permits O(1+E m^(1/12)) g's by monotonicity, giving O(m^(2θ−1/12)) pairs. For 1/8≤θ≤1/6, there are O(m^(1/6)) possible g's and O(1+E) q's per g; that gives the same bound and does not require the derivative sign at θ=1/6. For θ>1/6, g lies in O(δ) slots and each still allows O(1+E) q's, so there are O(m^(3θ−1/4)) pairs. The nonzero divisor cost is O_ε(m^ε). The zero branch satisfies G|4sm, q=ξ(g) exactly, and has O(δ) possibilities per allowed G. Its O_ε(m^(θ+ε)) count is dominated by both bounds in (2). All constants may depend on the fixed radius exponent θ.

## Archive and Slack inputs

The [odd-prime curvature resonance](heraclitus_erdos885_odd_prime_curvature_resonance_20261211.md), the mixed-branch warning, and the later Fekete shape corrections motivated keeping the first small derivative and retaining degenerate branches instead of estimating a full box. No Erdős grid exclusion is imported. Three other archive reads:

- [March Golden Shadow](https://github.com/eliottcassidy2000/math/commit/9d5509b08f9b32cc98d4523e57c0c57f07983389): a radical with a simpler second address can carry arithmetic that a single magnitude hides. Here the new read is the *lattice-valued* q near ξ(g), not just a continuous square root.
- [July signed tournament Vandermonde](https://github.com/eliottcassidy2000/math/commit/44589f5cf4fb006614684b768762a55c2d93a499): carry signs through cancellation before projecting to scores. Here swapping the two marked offset pairs leaves the same tangent factor only after changing the sign λ in the singleton term. This is a marked-coordinate analogy, not recovery from A000568 classes.
- [August three-slot resultant](https://github.com/eliottcassidy2000/math/commit/c5cd354fb2ce38481fccee85b0f68cf27c503132): eliminate the low moment exactly, and keep the zero-resultant fiber out of generic counting. Here the exact completion (1) and the separate divisor G|4sm do that job; no functional-moment theorem is imported.

The productive next attempt must go beyond this fixed mismatch and radius range, rather than adding fixed-mismatch near-edge examples and treating their increasing population as pointwise progress.

## Exact replay

Both signs at eighteen mismatch sizes; the same integer witnesses used for the radius lemma check the new tangent factor, its positive integer divisor and the scaled norm identity. This is not a fixed-center census.

~~~js
const ok=(x,m)=>{if(!x)throw Error(m)};
const T=n=>(n*n*n-n)/6n;
function root(n,k){let a=0n,b=1n<<BigInt(Math.ceil(n.toString(2).length/Number(k))+1);
while(b-a>1n){const x=(a+b)/2n;if(x**k<=n)a=x;else b=x;}return a;}
let checked=0;const used=new Set();
for(let s=1n;s<=18n;s++)for(let deg=45n;deg<=65n;deg+=2n)for(let t=1n;t<=5n;t++){
 const A=16n*(10n**deg+t), a=s*A, Nbase=16n*a*A;
 const k=(13n+t)*root(Nbase,3n)/(10n*s),l=16n*(root(a,3n)/70n+t);
 for(const sign of [-1n,1n]){
  const v4=sign*s,h4=-sign*(4n*a+s),b2=4n*a-sign*s;
  const j2=sign===1n?-4n*a-s+2n*l:4n*a+s+2n+2n*l;
  const e2=(sign===1n?4n-s:s+2n)-2n*l-4n*a*k;
  const n2=sign===1n?-(8n*A-2n)*j2+e2:(8n*A+2n)*j2+e2;
  const F4=10n*h4*h4+25n*h4+20n;
  const S4=e2*n2+j2*j2+b2*b2+5n*h4*h4+10n*h4+4n+v4;
  const num=h4*F4+v4*S4,den=4n*(h4+v4);
  ok(num%den===0n,'D integrality');const D=num/den;
  const W4=n2*n2+j2*j2+b2*b2+5n*h4*h4+9n*h4+v4;
  ok(W4%4n===0n,'W integrality');const W=W4/4n,m=W-D+1n;
  ok(D>0n&&8n*D**3n>m*m&&D**3n<m*m,'height bank');
  const r4=[h4+b2+n2-j2,h4+b2-n2+j2,h4-b2+n2+j2,h4-b2-n2-j2,-4n-4n*h4];
  ok(r4.every(x=>x%4n===0n),'integral offsets');const r=r4.map(x=>x/4n);
  ok(r.every(x=>x+m>=2n)&&new Set(r).size===5&&r.reduce((z,x)=>z+x,0n)===-1n,'distinct physical witness');
  const A2=r.reduce((z,x)=>z+x*x,0n),B3=r.reduce((z,x)=>z+x*x*x,0n);
  ok(m+D-A2===-sign*a&&B3+1n===-3n*sign*m*a,'quotient');
  ok(m*D%2n===0n&&r.reduce((z,x)=>z+T(m+x),0n)===5n*T(m)+m*D/2n,'exact target');
  const H=root(m,2n),F=root(s*s*m,4n),U=root(m,12n);
  const R=r.reduce((z,x)=>x>z?x:-x>z?-x:z,0n);
  const resid=8n*(2n*R-H-F/2n)*H-6n*D;
  ok(-10000n*U*H<=resid&&resid<=10000n*U*H,'sharp radius');
  const nFloor8=root(64n*W,2n);
  ok(nFloor8-4n*n2-7n*s>=-2n&&nFloor8-4n*n2-7n*s<=2n,'known sign-independent square offset');
  const key=[s,5n*T(m)+m*D/2n].join(':');
  ok(!used.has(key),'no collision across either signed bank in the controls');used.add(key);

  const abs=x=>x<0n?-x:x;
  const G=abs(h4), lam=-sign;
  const a2=sign<0n?abs(b2-j2)/2n:abs(b2+j2)/2n;
  const bBig2=sign<0n?abs(b2+j2)/2n:abs(b2-j2)/2n;
  const Z=bBig2-G, Q=n2-2n*bBig2, P=Q+G, divisor=(n2+G)/2n;
  ok((n2+G)%2n===0n && divisor>0n,'integer pivot factor');
  const K16=4n*m*(G-s)+4n*G*(G+2n*lam)**2n-G*P**2n;
  ok(K16===4n*divisor*(a2*a2-Z*Z),'signed completion and factor');
  ok(abs(K16)**3n<10n**18n*m*m,'physical error charge');
  if(K16===0n)ok(4n*s*m%G===0n,'zero-factor divisor');

  checked++;
 }
}
console.log(checked); // 1980
~~~
