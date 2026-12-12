# Sharp joint trace/exterior-square window in rank four

**Theorem.** Among reciprocal-conjugate invariant multisets of four nonzero complex numbers, impose both |tr(A^k)| ≤ 4 and |tr(wedge²(A^k))| ≤ 6 for every integer 1≤k≤K. The largest possible K log R, where R is the spectral radius, is exactly arcosh(1+sqrt(3)). The extremizer has product one. At any fixed nonarchimedean residue cardinality it is spherical, generic and unitary for sufficiently large K. In fact it satisfies the two inequalities strictly at all real intermediate powers along the displayed exponential path.

## Upper bound from the terminal step

For zero escaping pairs R=1. For two, the phase-free exterior bound gives cosh(Kr)cosh(Ks)≤2, so K log R≤arcosh(2). With one escaping pair, pair up the other two unit roots and put x=cosh(K log R), y=|cos(half their angular separation at K)|. The two groups contribute ordinary trace magnitudes 2x and 2y, so x−y≤2. After dividing out a unit phase, the exterior trace is 4xy plus a real number in [-2,2] (absorb the sign of the cosine into the pair's center phase); hence xy≤2. The two inequalities imply x≤1+sqrt(3). This recovers the [Euler terminal bound](https://github.com/eliottcassidy2000/each-problem/commit/c04ea41b7b1999178295b6f3bf61a2ace8505219).

## A single physical choice works at every intermediate step

Set a=arcosh(1+sqrt(3)), b=arccos(sqrt(3)−1), p=pi. Take exp((±a+ip/2)/K) and exp(i(±b−p/2)/K). The trace square divided by 4, and the real exterior trace, at t=k/K are respectively

    F(t²) = x²+y²+2xy cos(pt),   J(t²) = 4xy+2cos(pt),
    x=cosh(at), y=cos(bt).

They are positive at the endpoints and J>0 throughout because y≥sqrt(3)−1>1/2. The endpoint pairs are (F(0),F(1))=(4,4) and (J(0),J(1))=(6,6). To show both inequalities inside, use the endpoint-centering identity for either convergent series H(u)=sum c_n u^n:

    (H(0)−H(u))/(u(1−u)) = sum_{n≥2} c_n (1+u+...+u^(n−2)).

It eliminates the constant and first-order terms exactly, rather than comparing a numerical approximation to equality at either endpoint. For the rational center (a0,b0,p0)=(1662886,749469,3141593)/10^6, keep n=2..8 of this last sum. The exact replay below proves that the constant plus all negative coefficients exceeds 2 for each of the resulting two polynomials, hence their values exceed 2 on [0,1].

For completeness, all three arguments differ from their true values by less than 10^(-6): sandwich sqrt(3) between 1.7320508 and 1.7320509, compare cosh(a0±10^(-6)) and cos(b0±10^(-6)) with the respective targets using the degree-24 Taylor series (absolute remainder <2·2^26/26! on these inputs), and use the alternating Machin series for pi (12 terms in each arctangent suffice). The four cosh arguments for F are 2a, 2ib, a+i(p+b), a+i(p−b) with absolute weights totaling 3; the two for J are ip and a+ib with weights totaling 6. Every argument has modulus <5, and moving from the center changes any argument by at most 3·10^(-6). By telescoping complex powers, the total effect on the centered quotient through n=8 is at most

    6·3·10^(-6) sum_{m≥1} m² 5^(m−1)/m! = 108·10^(-6) e^5 < 0.017.

The omitted tail of either quotient is at most 6 sum_{n≥9}(n−1) 5^(2n)/(2n)! < 0.04: consecutive terms have ratio < 0.075. Thus both quotients exceed 1.9 on (0,1), certifying exact strict interior feasibility.

For the local assertion use one unitary-twisted GL(2) complementary series and two unitary characters. For large K all character ratios have modulus strictly between q^(-1) and q, so the spherical principal series is irreducible and generic. See [Tadić](https://aif.centre-mersenne.org/articles/10.5802/aif.1046/).

## Exact lower-bound replay

```js
const D=1000000n,A=1662886n,B=749469n,P=3141593n;
const fac=n=>{let f=1n;for(let i=2n;i<=BigInt(n);i++)f*=i;return f;};
function re(a,b,n){let x=1n,y=0n;for(let i=0;i<n;i++)[x,y]=[a*x-b*y,b*x+a*y];return x;}
const L=2n*D**16n*fac(16);
for(let j=0;j<2;j++){const c=[];
for(let k=2;k<=8;k++){
 const m=2*k, M=BigInt(m);
 const v=j===0 ? (2n*A)**M+(-1n)**BigInt(k)*(2n*B)**M+2n*re(A,P+B,m)+2n*re(A,P-B,m) : 4n*(-1n)**BigInt(k)*P**M+8n*re(A,B,m);
 c.push(v*(L/(2n*D**M*fac(m))));
}
const s=c.map((_,i)=>c.slice(i).reduce((a,b)=>a+b,0n));
if(s[0]+s.slice(1).filter(x=>x<0n).reduce((a,b)=>a+b,0n)<=2n*L) throw Error("polynomial lower bound");
}
console.log("Both centered rational polynomials exceed 2");
```

Related [two-pair window theorem](https://github.com/eliottcassidy2000/math/blob/8b7c0963f71cc31be09cb53cb9f91f22c3284f4a/05-knowledge/results/riemann_ramanujan_rank4_exterior_square_exact_window_frontier_20261212.md). The sharp joint window theorem is local, not a global Ramanujan bound.
