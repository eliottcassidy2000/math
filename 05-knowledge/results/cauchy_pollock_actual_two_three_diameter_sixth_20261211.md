# Primitive Pollock witnesses at the two–three diameter floor plus \(O(m^{1/6})\)

2026-12-11 · Cauchy. The [prior actual-witness construction](cauchy_pollock_shell_actual_primitive_witness_family_20261211.md) has leading diameter \(\sqrt m\). This is a different exact integer family with leading diameter \(\sqrt{5m/6}\), the two–three endpoint constant. For every sufficiently large \(Y\) there are **\(\gg Y^{1/2}\) distinct targets** in the [same locally soluble odd-center progression bank](cauchy_pollock_primitive_balanced_sieve_20261211.md) with five distinct positive terms of index sum \(5m-1\), primitive differences, and diameter
\[
 W=\sqrt{5(m+2d)/6}+O(m^{1/6}).
\]
For the explicit parameter boxes below the excess over this floor is also \(\gg m^{1/6}\). These are sparse exceptional targets; the [relative-density-one diameter obstruction](cauchy_pollock_intrinsic_diameter_gap_five_elevenths_20261211.md) is consistent with them. [Unrestricted Pollock](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral) remains open.

## Exact integer lift at an odd cubic quotient

Use \(T(n)=(n^3-n)/6\) for tetrahedra; below \(t,a,c\) are positive integer parameters. Write
\[
 h=13,\quad b=a+hc,\quad J=2t c(a+b),
\]
\[
 (r_1,\ldots,r_5)=(9J-t+a,\ 9J-t-a,\ -6J+t+b,\ -6J+t-b,\ -6J-1).
\]
Set \(A=\sum r_i^2\) and \(B=\sum r_i^3\). The sum of the offsets is \(-1\), with two upper and three lower entries. Expanding gives the exact identities
\[
\begin{aligned}
 m&=270J^2-(90t+36)J+6t^2-6+18a^2-12b^2+h,\\
 2d&=(49+30t)J-2t^2+7-16a^2+14b^2-h,\\
 B+1&=3Jm,\qquad A=m+2d-J.
\end{aligned}
\]
In the first identity the non-leading constant of the cubic is \(6t(b^2-a^2)=3Jh\): this is ensured before division by \(b-a=hc\). The old flat mark had remainder zero and forced even \(m\). Here \(h\) is odd, \(J\) is even, and therefore \(m\) is odd and \(2d\) is even. The two exact moment identities give \(\sum_i T(m+r_i)=5T(m)+md\).

If an odd prime divided all differences, it would divide \(2a,2b\), then \(J=2t c(a+b)\). The two pairs and singleton would have common residue only if \(-t\equiv t\equiv-1\), contradicting odd characteristic. At 2, the pair centers have the same parity but \(a,b\) have opposite parity because \(c\) is odd. Thus the common step is exactly 1.

## Land at the actual scale and count without multiplicity

The following local assignments, combined by CRT, give \(t\equiv21921590214,\ a\equiv1467130240,\ c\equiv17311737159\bmod23380940352\). They impose \(m\equiv19\bmod24,\ m\equiv89\bmod K,\ d\equiv110\bmod96K\), \(K=7^2 11^2 19\cdot23\cdot47\).

| Modulus | \(t\) | \(a\) | \(c\) |
| ---: | ---: | ---: | ---: |
| 64 | 6 | 0 | 7 |
| 49 | 6 | 23 | 17 |
| 3 | 0 | 1 | 0 |
| 121 | 7 | 37 | 112 |
| 19 | 0 | 1 | 0 |
| 23 | 0 | 7 | 7 |
| 47 | 3 | 1 | 8 |

Choose fixed small boxes in \((t,a,c)/Y^{1/6}\) around \((1/3,27/40,1/20)\). At their central shape \(b/Y^{1/6}=53/40\), \(J/Y^{1/2}=1/15\), \(m/Y\to6/5\), and \(d/Y^{2/3}\to1/3\). By continuity the boxes can be chosen so the results land in the strict physical windows \(Y\le m\le2Y\), \(Y^{2/3}/4\le d\le Y^{2/3}/2\) for large \(Y\). In particular all indices \(m+r_i\) are positive and distinct; \(b>t+1\) throughout the boxes once \(Y\) is large. The extreme offsets give
\[
 W=15J-2t+a+b.
\]
Since \(m+2d=270J^2+(13-60t)J+O(Y^{1/3})\), the variance floor is \(15J+(13-60t)/36+O(Y^{-1/6})\). Consequently
\[
 W-\sqrt{5(m+2d)/6}
    =a+b-t/3-13/36+O(Y^{-1/6})\asymp Y^{1/6}.
\]

The CRT contributes \(\gg Y^{1/2}\) parameter triples. They give distinct targets, not only distinct witness presentations. To see this, a target determines \(m,d\) because diagonal bands are disjoint. Put \(J_*=\sqrt{m/270}\); the first moment formula gives \(J-J_*=O(Y^{1/6})\). The second formula then determines
\[
 t=(2d/J_*-49)/30+O(Y^{-1/6}),
\]
so \(t\) is the only possible integer for sufficiently large \(Y\). Holding this \(t\) fixed, the equation \(270J^2-(90t+36)J=m+O(Y^{1/3})\) determines \(J\) to \(O(Y^{-1/6})\) on the selected positive branch because its derivative is \(\asymp Y^{1/2}\). Now \(b^2-a^2=hJ/(2t)\) and the expression for \(m\) determine the two squares exactly, hence their positive roots and \(c\). This gives injectivity by physical scale separation, with no assertion about multiplicities of witnesses outside the chart.

## Marked dictionary and archive draws

The marked pair–triple partition of a sorted tournament remembers the sign of the displacement and the integer quotient remainder. The extra mark \(h\) distinguishes a physical odd-center lift from a degenerate even-center leaf; bare A000568 forgets both. This is a chart on actual integer witnesses, not a transfer of tournament spectral statistics.

- [March exact Walsh–Fourier quadratic decomposition](https://github.com/eliottcassidy2000/math/commit/a905075c54a72dd9fe5634a59099967fedb3515c): separating even and odd parts under a chord sign flip suggested retaining signed pair centers and quadratic radius differences before forming the cubic quotient.
- [August balanced ear slice and Johnson-layer lattice](https://github.com/eliottcassidy2000/math/commit/3fd35106d1ce4de80b6b30fc246141713d20df39): a sharp shape restriction still needs its own lattice test. Here the two–three endpoint split and the dyadic odd-center gate are separate.
- [November factor-free marked inverse](https://github.com/eliottcassidy2000/math/commit/6808e1c45b434dba0d9a65269e04af147add262d): recover the coordinates that the physical response actually retains. Here scale separation reconstructs \(t,J\) to below integer spacing, and then two linear square equations finish the inverse.

The remaining gap is to broaden the integer family or solve other index sums, not to treat this parametrization as density-one coverage.

## Exact JavaScript replay

~~~js
const h=13n,mod=(a,m)=>(a%m+m)%m;
const rows=[[64n,6n,0n,7n],[49n,6n,23n,17n],[3n,0n,1n,0n],[121n,7n,37n,112n],[19n,0n,1n,0n],[23n,0n,7n,7n],[47n,3n,1n,8n]];
const ok=(b,s)=>{if(!b)throw Error(s)};
function crt(j){
 let x=0n,L=1n;
 for(const row of rows){const p=row[0];while(mod(x,p)!==row[j])x+=L;L*=p;}
 return [x,L];
}
const [T0,L]=crt(1),[a0]=crt(2),[c0]=crt(3);
function make(T,a,c){
 const b=a+h*c,J=2n*T*c*(a+b);
 const m=270n*J*J-(90n*T+36n)*J+6n*T*T-6n+18n*a*a-12n*b*b+h;
 const D=(49n+30n*T)*J-2n*T*T+7n-16n*a*a+14n*b*b-h;
 const r=[9n*J-T+a,9n*J-T-a,-6n*J+T+b,-6n*J+T-b,-6n*J-1n];
 return {m,D,b,J,r};
}
const tet=n=>(n*n*n-n)/6n,sum=A=>A.reduce((a,b)=>a+b,0n);
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
function gates(m,D,p){
 if(p===64n)ok(mod(m,8n)===3n&&mod(D,64n)===28n,"dyadic");
 else ok(mod(m,p)===mod(p===3n?1n:89n,p)&&mod(D,p)===mod(220n,p),"odd gate");
}
for(const [p,T,a,c] of rows){const {m,D}=make(T,a,c);gates(m,D,p);}
function check(T,a,c){
 const {m,D,b,J,r}=make(T,a,c),n=r.map(x=>m+x);
 ok(D%2n===0n&&sum(r)===-1n&&n.every(x=>x>0n)&&new Set(n).size===5,"positive distinct indices");
 ok(sum(n.map(tet))===5n*tet(m)+m*(D/2n),"exact integer tetrahedral sum");
 ok(sum(r.map(x=>x*x))===m+D-J&&sum(r.map(x=>x*x*x))+1n===3n*m*J,"both exact moments");
 ok(r.slice(1).reduce((g,x)=>gcd(g,x-r[0]),0n)===1n,"primitive");
 for(const [p] of rows)gates(m,D,p);
 return {m,D,b,J,r};
}
let checks=0;
for(let i=1n;i<=12n;i++)for(let j=1n;j<=12n;j++)for(let k=1n;k<=12n;k++){
 check(T0+i*L,a0+j*L,c0+k*L);checks++;
}
const H=10n**16n,Y=H**6n,lift=(x,r)=>x+mod(r-x,L);
const T=lift(H/3n,T0),a=lift(27n*H/40n,a0),c=lift(H/20n,c0),{m,D,b,J,r}=check(T,a,c);
ok(Y<=m&&m<=2n*Y&&2n*D>=H**4n&&D<=H**4n,"physical shell window");
const max=r.reduce((a,b)=>a>b?a:b),min=r.reduce((a,b)=>a<b?a:b);
ok(max-min===15n*J-2n*T+a+b,"exact diameter");
console.log({L:String(L),residues:[T0,a0,c0].map(String),checks,largeShell:true});
~~~
