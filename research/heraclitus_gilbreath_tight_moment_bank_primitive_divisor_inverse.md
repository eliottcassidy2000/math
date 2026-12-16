# An unconditional divisor inverse for tightly matched integer wheel banks

This converts [Cauchy's tightly matched bank constraint](https://github.com/eliottcassidy2000/math/blob/bec7956ac4dd6bacabdff2ab7cb44ed1d04b327d/research/gilbreath-inverse-clean-bank-matched-moments-force-alternating-pairs.md) into a finite divisor calculation for *given* moments, with no prime search cutoff. It is distinct from bounding the smallest counts and scanning an interval. It generalizes the [two-rate divisor inverse](https://github.com/eliottcassidy2000/math/blob/6a6fe2492f6c56ef7d1300225d31cbb0ff9ca8f2/research/gilbreath-clean-pair-diophantine-inverse-fixed-mean.md) to every tight order. It makes no claim to bound the first alias over all moment vectors.

## The integer interpolant

Let m≥1 and suppose there are exactly m+1 eligible-class counts (a_i>m), all integers. Write (D(t)=\prod_i(1-t/a_i)). Observe (D(0)=1,D(1),\ldots,D(m)). Use (W(t)=\prod_{j=1}^m(t-j)) and let B be the primitive integer polynomial of degree at most m proportional to the interpolant of the D values, signed so that (C=(-1)^m B(0)>0). This depends only on the observed moments. Define
`K=C · prod_{j=1}^m |B(j)|`.

Then for **every** possible constituent count u of **every** bank in this fiber, **B(u) is a positive divisor of K**. To enumerate the fiber:

1. For each positive divisor d of K solve B(u)=d in integers u>m.
2. For each such u form (A'=C uW(u)/B(u)). Discard noninteger A'.
3. Factor the monic polynomial (tW(t)-(A'/C)B(t)). Keep it exactly when it splits into m+1 allowed positive integer roots >m, with the required distinctness or prime eligibility.

The algorithm does not depend on how large the unknown primes are. The primitive normalization matters: it cancels content before forming K.

**Proof.** For a bank with product A', the monic root polynomial is (Q(t)=(-1)^{m+1}A'D(t)). Its values at 0 through m equal (-A'B(t)/C). Since it is monic of degree m+1, subtracting (tW(t)) determines its remaining coefficients from these m+1 values. Thus (Q=tW-(A'/C)B), so ((A'/C)B) has integer coefficients. Primitivity and Bézout give (C\mid A'). At a root u, (B(u)=C uW(u)/A'>0) and (A'/u\in\mathbb Z); consequently (B(u)\mid C W(u)). Also (B(j)-B(u)) is divisible by (j-u). Multiplying these congruences yields (B(u)\mid C\prod_j B(j)). Conversely the polynomial in step 3 has the prescribed normalized values and the right monic leading term. For realized data B is nonconstant: written before reduction as (A'B/C=tW-Q), its (t^m) coefficient is (\sum a_i-\sum_{j=1}^m j>0). All B(j) are nonzero since a_i>m. The divisor search is finite.

For any known flat bank, compute K by factoring only the small individual shifts a_i−j for j=0,...,m, and then removing the primitive content. For a longer fixed-length bank the same inverse can be used after guessing the extra smallest counts: when r counts remain with survival d=D(1)<1, the smallest is at most r/(1−d) by the union bound. Remove its factor from every observed moment and repeat until the tight order. This is a full finite inverse for fixed length, not a complexity claim.

## Quadratic case and literal shift-30 checks

For a reference triple (a,b,c), put N=abc, U=ab+ac+bc−2, V=a+b+c−3. Then B is ((N-Ut+Vt^2)/g), where (g=\gcd(N,U,V)). For a candidate u hitting unreduced value d, the other two counts have product (p=N(u-1)(u-2)/d) and sum (3-u+Vup/N). Thus there is no residual integer search. For the main eleven-mark chart and primes >335 the eligible count is q−11.

* The categorical examples (14,16,78) and (9,14,22) each have exactly two distinct-count banks in their respective unrestricted integer fibers. Their alternatives are (12,26,40) and (10,11,27), respectively. The primitive divisor lists have lengths 288 and 112.
* The chart's six literal prime triples (353,359,701), (389,587,701), (383,1867,2027), (617,1181,1831), (743,761,3037), and (353,587,701) are each unique in their respective integer fibers, with no upper cutoff on a possible alternative. This is not an exhaustion of every anchored triple or all chart moments.

```js

const sqrt=n=>{if(n<0n)return -1n;if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(1){const y=(x+n/x)>>1n;if(y>=x)return x;x=y;}};
const prime=n=>{if(n<2n)return false;for(let i=2n;i*i<=n;i++)if(n%i===0n)return false;return true;};
function solve(A){
 const [a,b,c]=A.map(BigInt),N=a*b*c,U=a*b+a*c+b*c-2n,V=a+b+c-3n;const gcd=(a,b)=>b?gcd(b,a%b):a; const g=gcd(N,gcd(U,V));
 const fac=new Map();for(const z of [a,b,c])for(let j=0n;j<=2n;j++){let n=z-j;for(let p=2n;p*p<=n;p++)while(n%p===0n){fac.set(p,(fac.get(p)||0)+1);n/=p;}if(n>1n)fac.set(n,(fac.get(n)||0)+1);}
 for(const [p,e] of fac){let x=g,n=0;while(x%p===0n){x/=p;n++;}if(e<3*n)throw Error('valuation');fac.set(p,e-3*n);}
 let divs=[1n];for(const [p,e] of fac){const base=divs.slice();let t=1n;for(let k=1;k<=e;k++){t*=p;for(const d of base)divs.push(t*d);}}
 let sols=new Set(),cand=new Set(), roots=0;
 for(const dd of divs){const d=g*dd;const h=U*U-4n*V*(N-d);if(h<0n)continue;const z=sqrt(h);if(z*z!==h)continue;for(const u of new Set([U+z,U-z])){
 if(u%(2n*V)!==0n)continue;const x=u/(2n*V);if(x<=2n)continue;cand.add(String(x));
 const P=N*(x-1n)*(x-2n);if(P%d)continue;const p=P/d;
 const S=V*x*p;if(S%N)continue;const s=3n-x+S/N;
 const H=s*s-4n*p;if(H<0n)continue; const Y=sqrt(H);if(Y*Y!==H||(s+Y)%2n)continue;
 const y=(s+Y)/2n,w=(s-Y)/2n;if(w<=2n)continue;
 const sol=[x,y,w].sort((x,y)=>x<y?-1:x>y?1:0);if(new Set(sol).size===3)sols.add(sol.join(","));
 }}
 return {A,divs:divs.length,cand:cand.size,sols:[...sols].sort(),primeSols:[...sols].filter(s=>s.split(",").every(x=>prime(BigInt(x)+11n)&&BigInt(x)+11n>335n))};
}

const eq=(A,L,n)=>{const z=solve(A);if(z.sols.join(";")!==L||z.divs!==n)throw Error(JSON.stringify(z));};
eq([14,16,78],"12,26,40;14,16,78",288);
eq([9,14,22],"10,11,27;9,14,22",112);
for(const P of [[353,359,701],[389,587,701],[383,1867,2027],[617,1181,1831],[743,761,3037],[353,587,701]]){
 if(!P.every(p=>prime(BigInt(p))))throw Error("primality");
 const A=P.map(q=>q-11), z=solve(A);
 if(z.sols.length!==1||z.sols[0]!==A.join(","))throw Error(JSON.stringify(z));
}
```

This is arithmetic recovery of finite CRT rates. It neither estimates endpoint primality nor asserts that the original shift-30 chart has or lacks a tight alias at some other moments.
