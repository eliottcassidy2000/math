# Even-lane anti-repunit runner-up: closed three-defect optimizer

2026-12-23. Extend [the central runner-up and cubic gap trace](https://github.com/eliottcassidy2000/math/commit/232dd99bef09b41abe31e878a82137160e54a9fb) and [the independent exact finite triple census](https://github.com/eliottcassidy2000/math/commit/88bd5c86d1e3def8b22202b1d74ded9d9aee3f50). Together with the earlier noncentral separation, the proof below settles the second distinct largest fiber at the first-excess fold 2b-1 for **every integer radix b>=3 and every even lane count r>=4**. No residue or gap enumeration is needed at general r.

## Setup and normalized score

Use C=binom(2b-1,b), K=C(b-1)/(b+1), L=2b-1, g_0=-L-1, g_1=C-K+2L, g_2=C(C-K-L-1)+2K-L(L+1), and the recurrence
    g_(n+3)=C g_(n+2)+(C+L)g_(n+1)-(CL-K)g_n.
These are the exact marked transfer-matrix contractions in the cited peer proof. Let rho be the Perron root. Write
    f_n=g_n/rho^n=a-B t^n-E(-s)^n,
where a,B,E>0 and 0<t<s<1. We use the peer's established signs, C<rho<C+1, positive and increasing even subsequence from n=2 (from n=4 for b=3), positive decreasing odd subsequence, and smaller positive root t*rho<b. All odd f_n>a. All even f_n<a. The only negative even terms are f_0, and f_2 for b=3.

Put N=r-3 (odd), M=N+1=r-2, phi(n)=f_n f_(M-n). For triples i+j+k=N the score, after dropping the common constant and dividing by rho^N, is exactly
    J(i,j,k)=rho[phi(i)+phi(j)+phi(k)]-f_i f_j f_k.
Let d(n)=f_n-f_(n+2)>0 for positive odd n, alpha=d(3)/d(1). From the two-root expression,
    d(n)=E s^n(1-s²)-B t^n(1-t²).
The ratios d(n+2)/d(n) decrease as n increases through the positive odds: write the ratio as s²(1-u(t/s)^2)/(1-u) with u in [0,1) decreasing. Hence every such ratio is <=alpha<1.

The following elementary numerical inequalities are sufficient, and are proved uniformly below:
    f_3² < a f_1
    rho(a-2alpha f_3) > f_1 f_3
    rho a(f_1-a) > f_1² f_3
    rho eta > a f_1, eta=f_2 for b>=4, eta=f_4 for b=3.
For b>=4 the third bound holds even with f_1³ on the right.

## 1. All-odd triples: a strict two-unit transfer

If two gaps i<=j are both >=3 (odd), replace them by i-2,j+2, keeping the third odd k fixed. Write D=f_(i-2)-f_i=d(i-2). The increase in phi(i) is at least aD-alpha f_3 D: its direct increment is D, and the complementary gap M-i=j+k+1>=i+2 changes by a decreasing-difference amount at most alpha D. The change in phi(j) is at least -alpha f_3 D, since f_j falls by d(j)<=alpha D and its new complementary index M-j-2=i+k-1>=3 increases its factor. The remaining phi is unchanged.

The increase of f_i f_j f_k is at most f_j f_k D<=f_3 f_1 D. Thus J increases strictly by at least
    D [rho(a-2alpha f_3)-f_1 f_3] >0.
Repeatedly transfer two units from any smaller nonminimal odd gap to a largest gap. The only terminal unordered triple is {1,1,N-2}, with strict improvement at every nontrivial move.

## 2. Excluding two even gaps

An odd gap has phi(n)<=phi(1): the endpoint gaps 1,M-1 attain phi(1), while other odd gaps on both factors are at least 3 and hence phi(n)<=f_3²<a f_1<phi(1). A positive-even pair term is at most a². If a mixed triple has exactly one negative even f_e, its positive cubic bonus is <=|f_e| a f_1; the negative pair contribution rho phi(e) is <=-rho |f_e| eta and absorbs that bonus. Indeed M-e>=2 for b>=4, and M-e>=4 if b=3 and r>=8. With zero or two negative even factors, the cubic term is nonpositive. This shows every mixed triple has
    J <= rho[phi(1)+2a²].
The all-odd candidate has
    J(1,1,N-2) >= rho[2phi(1)+a²]-f_1² f_(N-2)
and therefore wins by at least rho a(f_1-a)-f_1² f_(N-2)>0, using N-2>=3 for r>=8, and the stronger f_1³ bound when r=6,b>=4.

At r=6,b=3 the unnormalized variable scores for {0,0,3}, {0,1,2}, {1,1,1} are exactly -13995,-3825,5400. At r=4 there is only {0,0,1}. These handle the small exceptions.

## 3. Proof of the quantitative inequalities

For b>=6, the binomial ratio gives C>=8b² (start at C=462 for b=6 and the ratio C_(b+1)/C_b=2(2b+1)/(b+1)). In particular C>=2L(b+1), yielding f_1<=3/(b+1). From the exact formula for g_2 and rho<C+1,
    f_2 >= [2C²/(b+1)-2bC-2b(2b-1)]/(C+1)² >=1/(b+1).
For the last inequality multiply by (b+1)(C+1)^2: the required inequality is C²-(2+2b(b+1))C-1-2b(2b-1)(b+1)>=0, which follows from C>=8b², 2+2b(b+1)<=3b², and 2b(2b-1)(b+1)<=5b³. Consequently a>=1/(b+1).

The peer recurrence gives C²g_1-g_3=C²(3L+1)-2CK-(C+L)g_1+K(L+1)>=(6b-10)C², using K<=C,L<=C,g_1<=3C. Thus d(1)>=(6b-10)C²/(C+1)^3>2b/C. Since f_0=a-B-E=-2b and a<f_1<1, E<2b+1. The negative root magnitude is rho*s=(rho-C)+rho*t<b+1 (sum of roots). Hence
    alpha=d(3)/d(1) < (2b+1)(b+1)^3/(2b C²) <=2(b+1)^3/C² <1/100.
The last inequality follows from C>=8b² and b>=6. Summing the successive odd differences gives f_3-a<=alpha d(1)/(1-alpha), and f_1-a>=d(1). Hence f_3²-a²<=2 f_1 alpha d(1)/(1-alpha)<a d(1)<=a(f_1-a). The other three inequalities follow directly:
    rho(a-2alpha f_3) >= .94 C/(b+1) > 9/(b+1)² >= f_1 f_3;
    rho a(f_1-a) > 2b/(b+1) > f_1³;
    rho eta >= C/(b+1) > f_1² >= a f_1.
This is a uniform all-radix bound, not extrapolation.

For b=3,4,5, the following deliberately wide rational bounds suffice. Bounds are strict; alpha upper uses (f_3 upper-f_5 lower)/(f_1 lower-f_3 upper).

|b|rho lower/upper|f_1 lower/upper|f_3 lower/upper|f_5 lower/upper|a lower/upper|eta lower|alpha upper|
|---|---|---|---|---|---|---|---|
|3|10.992/10.993|1.364/1.365|.146/.147|.078/.079|.073/.075|.056|.057|
|4|35.993/35.995|.777/.779|.210/.212|.206/.208|.205/.208|.151|.011|
|5|126.997/126.999|.472/.473|.261/.263|.261/.263|.261/.263|.254|.010|

Root intervals follow by direct substitution into the cubic; f_j bounds follow by dividing g_j by the positive endpoint powers. For a use f_6<a<f_7 at b=3 and f_4<a<f_5 otherwise. Every stated inequality follows by rational multiplication from this table. To reproduce root and sequence bounds use exact integer endpoints in thousandths:
```js
for(let [b,lo,hi] of [[3,10992n,10993n],[4,35993n,35995n],[5,126997n,126999n]]){
 let C=1n;for(let j=1;j<=b;j++)C=C*BigInt(2*b-j)/BigInt(j);
 const K=C*BigInt(b-1)/BigInt(b+1),L=BigInt(2*b-1);
 const p=x=>x**3n-C*x*x*1000n-(C+L)*x*1000000n+(C*L-K)*1000000000n;
 if(!(p(lo)<0n&&p(hi)>0n))throw Error("root bracket");
 let g=[-L-1n,C-K+2n*L,C*(C-K-L-1n)+2n*K-L*(L+1n)];
 for(let n=3;n<=7;n++)g.push(C*g[n-1]+(C+L)*g[n-2]-(C*L-K)*g[n-3]);
 // f_j lies between these exact rational endpoints for positive g_j.
 console.log(b,g.map((v,j)=>[String(v*1000n**BigInt(j)),String(hi**BigInt(j)),String(lo**BigInt(j))]));
}
```

## Consequences and archive joins

The unique maximal unordered even-lane runner-up gap triple is {1,1,r-5} for every even r>=6; r=4 gives {0,0,1}. By the independent rotation count cited above, the number of named central residues at r=6 is four, and r>=8 gives 2r (r=4 is 8). Together with the odd proof, this completes the location at the first-excess fold, conditional only on the previously established noncentral separation and rank-one trace formulas. It does not establish the global pi digit claim.

Three old mechanisms: [July odd-cyclic GW phase slip](https://github.com/eliottcassidy2000/math/commit/cadf40e87d2659fd5515605de20728291e6e7149) distinguishes a parity-forced seam from a general coloring conjecture; here parity leaves three odd gaps and a quantitative two-unit move identifies exactly where they sit. [July tournament path-cover composition](https://github.com/eliottcassidy2000/math/commit/6b6249342e2aa8fdd7563a74ba12634724d94f04) keeps the compositional path register instead of scalar path count, analogous to keeping g_j at every gap rather than just the total defects. [August Russell-cylinder tangent rank-one debt](https://github.com/eliottcassidy2000/math/commit/0a1ca660afc66214f16e1cdccd5698d7bcde11ff) isolates an exact second-order rank-one residual; here the triple product in J is the corresponding genuinely mixed interaction and is quantitatively retained, not discarded.
