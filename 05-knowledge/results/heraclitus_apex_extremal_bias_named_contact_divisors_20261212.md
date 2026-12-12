# Extremal apex bias forces marked shell divisibility

Dec. 12, 2026. Extends [Ramanujan's weighted bias extrema](https://github.com/eliottcassidy2000/math/commit/0b98d29a6cd206dfd3f1876eb16e6260b1d092c4). The 55-wing optimum is attainable by a positive weighted distribution, but any equal-weight realization of that **exact maximal bias** has a number of rows divisible by **5,876,640**. This is not a bound for smaller or zero bias. The obstruction comes from named contact counts inside individual signed-size shells, not just the four shell probabilities.

## Four-shell data

Use the [cross-moment constraints](lagrange_apex_cross_moment_mask_banks_20261212.md): distinct pair and quadruple sign products have mean zero; singleton and triple sign products have common mean μ. For T the row sum, E[T²]=n, E[T⁴]=3n²−2n, E[T³]=n²E[T], and μ=E[T]/n. Conversely these equations are sufficient on an exchangeable distribution, by expanding the same moments.

For each row below, the quartic with the four listed roots is nonnegative on the allowed lattice T∈{−n,−n+2,…,n}: its two negative intervals are gaps between consecutive allowed sizes. Taking its expectation gives an upper bound on μ, since if its coefficients are q_j the coefficient of E[T] is q_3 n²+q_1<0. Equality requires support on those four roots. Solve the four moment constraints (normalization, second, fourth, and E[T³−n²T]=0) to get the shell weights w_j. All are positive; conditional uniformity on each shell attains the bound.
```
n    roots           exact maximum   shell probabilities
27   -3,-1, 9,11     7/708           975/1652  423/2360   377/2360    117/1652
34   -4,-2,10,12     2/289           319/952   209/476     61/476      93/952
55   -5,-3,13,15     139/40810       1789/6360 845/1696   3895/35616  1649/14840
89   -5,-3,17,19     685/407442      47727/67144 853/11990 8117/71940  21193/201432
```

## Named one- and two-contact constraints

Let N be the number of equal-weight rows, k_j=(n+t_j)/2 the number of plus contacts in shell j, and I_u the plus indicator of a given contact. For two labels u,v the expectation of (I_u−I_v)T^m is zero for 0≤m≤3: after Boolean reduction it is a polynomial of degree ≤4, and every such character's expectation depends only on its degree. The 4×4 Vandermonde matrix in the distinct t_j is invertible. Hence every individual shell has uniform singleton incidence, **without any assumption of exchangeability**. In particular N w_j k_j/n must be integral for every j.

Likewise for a named unordered pair let b_j be its number of joint plus rows in shell j. Put z_j=w_j k_j(k_j−1)/(n(n−1)). Comparing any pair with the label average and testing against T^m for 0≤m≤2 gives
```
 (b_j−N z_j)_j = λ v,  where  Σ_j v_j t_j^m=0, m=0,1,2,
```
with v the primitive integer null vector. Thus each N(v_i z_j−v_j z_i) must be integral. This condition is even sufficient for the existence of an integer four-vector b satisfying those linear equalities for an isolated pair: primitivity gives an integer row pairing to 1 with v, which absorbs the free multiple. It is *not* sufficient to realize all pair counts simultaneously by masks.

Take the lcm of the relevant denominators, including 16 because any mixed pattern on four named contacts has mass 1/16. The exact divisibility tests yield
```
 n    shell mass only   plus named singles   plus named pairs
27           33,040              99,120             99,120
34            1,904              32,368             32,368
55          178,080           1,958,880          5,876,640
89        2,014,320         179,274,480        179,274,480
```
For example at 55, the primitive pair null vector is (4,−5,5,−4); its congruences contribute an additional factor 3 beyond the already much stronger named-singleton count. This illustrates why optimizing weighted moments on shells does not settle their realization as a short integer bank. Negative maximal bias is the complement of the positive case, so the same divisibility applies.

## Exact replay

```js
const gcd=(a,b)=>b?gcd(b,a%b):(a<0n?-a:a);
const rat=(a,b)=>{const d=gcd(a,b)*(b<0n?-1n:1n);return [a/d,b/d];};
const det=A=>{if(A.length===1)return A[0][0];return A[0].reduce((s,x,i)=>s+(-1n)**BigInt(i)*x*det(A.slice(1).map(r=>r.filter((_,j)=>j!==i))),0n);};
function verify(n,roots){
 n=BigInt(n);roots=roots.map(BigInt);
 const y=[1n,n,3n*n*n-2n*n,0n],m=roots.map(t=>[1n,t*t,t**4n,t*(n*n-t*t)]),A=m[0].map((_,i)=>m.map(r=>r[i])),d=det(A);
 const w=roots.map((_,i)=>rat(det(A.map((r,j)=>r.map((v,l)=>l===i?y[j]:v))),d));
 if(w.some(([a,b])=>a<=0n||b<=0n))throw 'nonpositive';
 let q=[1n];for(const t of roots){let z=[0n,...q];q.forEach((v,i)=>z[i]-=v*t);q=z;}
 for(let t=-n;t<=n;t+=2n)if(q.reduce((s,x,i)=>s+x*t**BigInt(i),0n)<0n)throw 'negative';
 if(-q[3]*n*n-q[1]<=0n)throw 'wrong direction';
 let mu=rat(y[2]+q[2]*n+q[0],n*(-q[3]*n*n-q[1]));
 let [a,b]=w.reduce(([a,b],[x,y],j)=>rat(a*y+b*x*roots[j],b*y),[0n,1n]);let actual=rat(a,b*n);
 if(actual.join()!=mu.join())throw 'not tight';
 return [String(n),roots.map(String),mu.join('/'),w.map(r=>r.join('/'))];
}
const lcm=(a,b)=>a/gcd(a,b)*b;
for(const [n,ts0] of [[27,[-3,-1,9,11]],[34,[-4,-2,10,12]],[55,[-5,-3,13,15]],[89,[-5,-3,17,19]]]){
 const ts=ts0.map(BigInt),N=BigInt(n),data=verify(n,ts0),w=data[3].map(x=>x.split('/').map(BigInt));
 let D=16n,E=16n;const k=ts.map(t=>(N+t)/2n);
 for(let j=0;j<4;j++){const [a,b]=w[j];D=lcm(D,b);E=lcm(lcm(E,b),rat(a*k[j],b*N)[1]);}
 const M=[0n,1n,2n].map(e=>ts.map(t=>t**e)),C=ts.map((_,i)=>(-1n)**BigInt(i)*det(M.map(row=>row.filter((_,j)=>i!==j))));
 const g=C.reduce(gcd,0n),v=C.map(c=>c/g);
 const z=w.map(([a,b],i)=>rat(a*k[i]*(k[i]-1n),b*N*(N-1n)));
 let F=E;for(let i=0;i<4;i++)for(let j=0;j<i;j++){const [a,b]=z[i],[c,d]=z[j];F=lcm(F,rat(v[i]*c*b-v[j]*a*d,b*d)[1]);}
 console.log(data,[D,E,F].map(String));
}
```
