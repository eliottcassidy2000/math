# Exact fifth-depth disjoint rank-eleven local torsion benchmark

Extends [the rank-price law](https://github.com/eliottcassidy2000/absolute-shtuka/blob/243e9e64974fff1a43f4a20ce9e99a256808d346/research/heraclitus-project03-seven-cycle-sharp-third-depth-and-prime-price.md) and [the exact lower ladder](https://github.com/eliottcassidy2000/math/blob/f5df65428964afb9d1a3f84c2e27b378f5062484/research/littlewood-project03-disjoint-rank-five-nine-exact-prime-root-minima.md). Restricted to rank-optimal disjoint nonblind ordinary cycles in the saturated three-clock model, q>=2, pairwise coprime clock counts. Not global absolute shtuka reconstruction.

**Result.** At E=5, r=11, the minimum prime is 123869028744067904212095406243098296953; the minimum nonpivot root count is 4543659111774486680. Both are attained by a matrix with Smith (1^10,p^5).

Write B for summed half-lengths, m<n for the first two clocks, h>=12 for the third, and Q=qhk>=24 so p=1+Qmn. The incidence-minor bound yields p^5<=(B/11)^11, B<=m-1, hence p>(121Q)^11. Q>=25 exceeds our witness, so Q=24, q=2,h=12,k=1. Both m and n therefore are odd and coprime to 12 and one another. The continuous ratio (m-1)^11/(24m(m+2)+1)^5 increases for m>1 by logarithmic differentiation. It fails the necessary bound at m=2271829555887243283, so m>=2271829555887243285. Enumerating odd m,n below the exhibited prime and testing 11^11 p^5<=(m-1)^11 leaves 43 pairs; all 42 lower candidates fail Fermat at base 2. The remaining candidate has the following complete order certificate.

Use m=2271829555887243341, n=2271829555887243353, p=123869028744067904212095406243098296953. Their factorizations are (11,70113313,2945659687) and (17,19,31,53,9791,2161,202327); generator 10 has order p-1. Ten rows b_i e_i-e_(i+1) and terminal row c are
    b=(206529959551457220,206529959547892019,206529959662188924,206529959609941609,206529959713661471,206529959645502140,206529959670733058,206529959703602272,206529959541828604,206529959725892332)
    c=(-2009321947849127,-2355770359183603,-3008210821816351,-4256593167328675,-528437733295061,-1015593919553912,-296608487388586,-1849290812096248,-1260706522009890,-83253360682409979,206529959514543691).
Mixed-radix nested evaluation equals p^5. The ten chain rows have a unit minor on their last ten columns, hence the claimed Smith factors. The positive terminal budget 206529959514543691 exceeds negative budget 99833894452931432. B=2271829555887243340=m-1; (B-1)^11<11^11 p^5, proving sharp root count at p and all larger primes. Allocate disjoint nonblind blocks of both first shores, specifying positive and negative third-shore traversals padded by the blind zero. Each first/second coordinate pair is distinct, and CRT realizes all 2B roots symbolically. This is not a materialized physical bank.

## Exact replay
```js
const P=123869028744067904212095406243098296953n,m=2271829555887243341n,n=2271829555887243353n,b=[206529959551457220n,206529959547892019n,206529959662188924n,206529959609941609n,206529959713661471n,206529959645502140n,206529959670733058n,206529959703602272n,206529959541828604n,206529959725892332n],c=[-2009321947849127n,-2355770359183603n,-3008210821816351n,-4256593167328675n,-528437733295061n,-1015593919553912n,-296608487388586n,-1849290812096248n,-1260706522009890n,-83253360682409979n,206529959514543691n],fm=[11n,70113313n,2945659687n],fn=[17n,19n,31n,53n,9791n,2161n,202327n];
const gcd=(a,b)=>b?gcd(b,a%b):a;
const pow=(a,b,m)=>{let x=1n;for(;b;b>>=1n,a=a*a%m)if(b&1n)x=x*a%m;return x};
const f=[2n,3n,...fm,...fn];
for(let z of f)for(let d=2n;d*d<=z;d+=(d===2n?1n:2n))if(z%d===0n)throw Error("factor");
if(fm.reduce((x,z)=>x*z,1n)!==m||fn.reduce((x,z)=>x*z,1n)!==n||P!==24n*m*n+1n||gcd(m,n)!==1n||gcd(m*n,12n)!==1n)throw Error("clock");
if(pow(10n,P-1n,P)!==1n||f.some(z=>pow(10n,(P-1n)/z,P)===1n))throw Error("order");
if(c.reduceRight((x,z,i)=>z+(i<b.length?b[i]*x:0n),0n)!==P**5n)throw Error("det");
let pos=c.reduce((s,x)=>s+(x>0n?x:0n),0n),neg=c.reduce((s,x)=>s+(x<0n?-x:0n),0n);
let B=b.reduce((s,x)=>s+x,0n)+(pos>neg?pos:neg);
if(B!==m-1n||(B-1n)**11n>=11n**11n*P**5n||3025n**11n<=P)throw Error("budget");
const start=2271829555887243285n;
if((start-3n)**11n>=11n**11n*(24n*(start-2n)*start+1n)**5n)throw Error("start");
let count=0;
for(let a=start;24n*a*(a+2n)+1n<=P;a+=2n)
for(let z=a+2n;24n*a*z+1n<=P;z+=2n){
 let p=24n*a*z+1n;
 if(gcd(a*z,12n)!==1n||gcd(a,z)!==1n||11n**11n*p**5n>(a-1n)**11n)continue;
 if(p!==P){if(pow(2n,p-1n,p)===1n)throw Error("candidate");count++;}
}
if(count!==42)throw Error("count");
```

## Crosswalk
- [S64 tournament evaluation and cyclotomic algebra](https://github.com/eliottcassidy2000/math/blob/2476ce4fbe27a5d5ff644c860ba11a48734f881d/04-computation/deeper_23_algebra.py): coupled polynomial evaluation motivates a chained determinant evaluation, not a numerical identification.
- [S494 additive basis normal forms](https://github.com/eliottcassidy2000/math/blob/2476ce4fbe27a5d5ff644c860ba11a48734f881d/04-computation/additive_basis_normal_forms_s494.py): Zeckendorf recurrence atoms and local carries motivate adjustable radix and controlled negative remainder.
- [THM-4057 Stern-Brocot edge tournament](https://github.com/eliottcassidy2000/math/blob/b01b6fca7a6da5996d5b639e429845b0614e2b0b/04-computation/stern_brocot_rational_edge_tournament_thm4057.py): successive quotient steps preserve a terminal integer and its edge label, though the present mixed radix is not a continued fraction.

Shared-path geometries may lower the count, as Euclid's overlapping dual Laplacian shows. This is a sharp disjoint benchmark, not a lower bound for overlapping cycles.
