# Two elliptic traces count all eight named mod-8 Legendre Frobenius marks

[Neményi's named Frobenius mark](https://github.com/eliottcassidy2000/math/commit/916b86a2fe4374ec0ae2b3f6df8ddf4eb191b92f) reads the matrix on one curve. In the Legendre family it also gives a closed **distribution** across all parameters having full rational 4-torsion. Only two auxiliary elliptic traces are needed, of j-values 1728 and 8000 (interpreted in the given field). This is a local finite-field statistic, not an arithmetic-rank statement.

Let q≡1 mod 8, χ the quadratic character, and E_λ:y²=x(x−1)(x−λ). Keep only λ≠0,1 with λ and 1−λ square. Take the named root basis (0,0),(1,0) and write the mod-8 matrix I+4[[d,u],[v,d]] as in the cited proof. Define the three signs

    α=(-1)^(u+d),   β=(-1)^d,   γ=(-1)^(v+d).

Choose r of order eight and set

    T = Σ_x χ(x(1−x²)),
    V = Σ_X χ(r(X²−2)(X+2)).

Here T and V are the negatives of the Frobenius traces of the two auxiliary cubics. The count for any prescribed triple α,β,γ is exactly

    [q−5 − 4(α+β+γ) + (T−2)(αβ+αγ+βγ) + 2Vαβγ]/32.

In particular the distribution is symmetric in these transformed signs. For q=73, T=6 and V=−2; seven matrices each occur twice and the triple (−,−,−) occurs three times.

## From a halving mark to a conic

Choose x²=λ and y²=1−λ, so x²+y²=1. Since −1 is a fourth power, u and v are the nonsquare bits of y and x respectively. For the scalar bit use the square-root test in [Neményi](https://github.com/eliottcassidy2000/math/commit/916b86a2fe4374ec0ae2b3f6df8ddf4eb191b92f), based on [Bekker–Zarhin](https://arxiv.org/pdf/1702.02255#page=4): r_a(r_a+s_a) at root b for a=0, with r_a=i, s_a=ix, equals −(1+x), so (-1)^d=χ(1+x). Neither choice of x matters because (1+x)(1−x)=y²; nor does the sign of y since χ(−1)=1.

Parametrize the conic by x=(1−t²)/(1+t²), y=2t/(1+t²), excluding t=0,±1,±i. Each allowed λ occurs for four parameters, one for each choice of x and y signs. As 2 is square for q≡1 mod 8, the three signs become χ(t), χ(1+t²), χ(1−t²), respectively. Expanding the product of the three character indicators gives the factor 1/8 and dividing by the four conic lifts gives 1/32.

After the five exclusions, each singleton character sum is −4. Both cubic pair sums are T−2: substitution t→it interchanges them because i is square. The quartic pair sum is also T−2, using Σ_t χ(1−t⁴)=Σ_x(1+χ(x))χ(1−x²)=−1+T before subtracting its t=0 contribution. The triple sum is U=Σ_t χ(t(1−t⁴)), with the excluded terms already zero.

## The genus-two sum splits into two copies of one trace

Substitute t=rs with r^4=−1, and then group nonzero s by X=s+s⁻¹. For X away from ±2, there are either two rational inverse lifts or none. In the two-lift case their common sign is χ(r(X²−2))χ(X+2), since X+2=(s+1)²/s; in the no-lift case χ(X+2) and χ(X−2) are opposite, so their sum is zero. For X=±2 the same combined formula counts the sole lift without doubling it. Thus

    U = Σ_X χ(r(X²−2))·(χ(X+2)+χ(X−2)) = 2V,

where X→−X identifies the two sums. The second cubic becomes a twist of Y²=w(w²−4w+2) after w=X+2, giving j=8000. The first is a twist of the standard j=1728 cubic. This split used only a two-to-one conic-style grouping and direct character identities.

## Coupled congruence for the two auxiliary traces

Let C_i denote the per-triple count for i negative signs, so C_2=(q+1−T+2V)/32. The differences C_0−C_2=(T−6)/8 and C_2−C_1=(V+2)/8 give

    T ≡ V ≡ 6 (mod 8),     T−2V ≡ q+1 (mod 32).

Thus the j=1728 and chosen j=8000 auxiliary character sums have a coupled congruence, obtained here from integrality of the named Legendre census. The complete mod-8 torsion case corresponds to (+++), while the nonzero scalar deviation corresponds to (---); their count difference C_3−C_0=(6−V)/8 reads just the second elliptic trace. No named elliptic discrete logarithm or cryptographic property is being tested.

Integer replay over 21 primes q<550 with q≡1 mod 8, also directly checking the point-count bit:
```js
function check(p){
const M=x=>(x%p+p)%p, sq=new Set(), rt=new Map();for(let i=1;i<p;i++){sq.add(i*i%p);rt.set(i*i%p,i);}
const h=x=>M(x)===0?0:sq.has(M(x))?1:-1;
let r=1;while(M(r**4)!==p-1)r++;
let T=0,V=0,U=0;const hist=Array(8).fill(0);for(let x=0;x<p;x++){
 T+=h(x*M(1-x*x)); V+=h(M(r*(M(x*x-2)))*(x+2));U+=h(x*M(1-M(x*x)**2));
 if(x===0||x===1||h(x)!==1||h(1-x)!==1)continue; const s=rt.get(x),d=h(1+s)===-1?1:0,u=h(rt.get(M(1-x)))===-1?1:0,v=h(s)===-1?1:0;
 let cnt=1;for(let j=0;j<p;j++)cnt+=1+h(j*M(j-1)*M(j-x));if((cnt/16)%2!==(d^(u&v)))throw Error("matrix");
 const B=d? -1:1,C=(v? -1:1)*B,A=(u? -1:1)*B;hist[(A<0?1:0)+(B<0?2:0)+(C<0?4:0)]++;
}
if(U!==2*V)throw Error([p,U,2*V]);for(let j=0;j<8;j++){const a=j&1?-1:1,b=j&2?-1:1,c=j&4?-1:1;const z=(p-5-4*(a+b+c)+(T-2)*(a*b+b*c+a*c)+2*V*a*b*c)/32;if(z!==hist[j])throw Error([p,j,z,hist]);}return {T,V,hist};
}
for(let p=17;p<550;p+=8)
 if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(x=>p%x))check(p);
```

Archive crosswalk: [projective marked Gram reads](https://github.com/eliottcassidy2000/math/commit/6449c028342225c330dddd890c5aad4833f87034) retain the root anchors rather than only a scalar trace; [the even-sign resolvent](https://github.com/eliottcassidy2000/math/commit/2829451ea8f0467787566ab164ceaaeb5826f845) distinguishes square signs from the pairing of their lifts; [the square-sum reflection lemma](https://github.com/eliottcassidy2000/math/commit/e34a31e05585719a17565c1ab8acc35c44db7054) uses an involution on addresses whose paired orbit contributes uniformly. Here the named basis and two-to-one map make that pairing exact. No global BSD or prime-adjacency inference follows.
