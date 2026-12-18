# The even twin-reflection first-hit wall through 250,000 shortcuts

The [exact 1,440-step wall](https://github.com/eliottcassidy2000/math/blob/1110f3a1a878eda456fd695b47cc00154b327e49/research/littlewood-collatz-144-1440-exact-first-hit-wall.md) compares the even arm A(s)=61118+531441s to its marked minimum m(s)=25339+196608s, s≥0, after the t=8s cut. The same symbolic wall is now verified **for all s through 250,000 shortcuts**: the numerical first strict drop is exactly the first prefix j satisfying

    531441·3^o < 196608·2^j,

where o is the number of odd steps seen. If there is no such prefix through the horizon, neither test has crossed. This is a theorem for a finite horizon, not an infinite descent proof.

## Two inexpensive integer fences

Write A=a+us, m=c+vs, let Y=2^j, and let P=3^b where b is the first permitted odd count (uP≥vY). If a prefix has o≥b, the lower bound from discarding all odd +1 terms is (a+us)P/Y. Its being ≥m is the linear inequality

    (uP−vY)s ≥ cY−aP.

If a prefix is the first forbidden one and no numerical drop has occurred, each pre-step value was at least m. Before that prefix, the normalized initial height is at most u/v. At the forbidden prefix set o=b−1; smaller odd counts can only reduce the upper bound. The extra odd factors are bounded by (1+1/(3m))^o ≤ 1/(1−o/(3m)) whenever o<3m, by the binomial coefficient bound C(o,i)≤o^i and a geometric sum. A sufficient test is therefore the **strict linear inequality**

    3m(vY−uP/3) > (b−1)vY.

In particular it implies o<3m, so no separate hypothesis on the binomial bound is needed. Both tests use only shifting powers of two and multiplying powers of three, with no large exponentiation at each prefix.

Through 250,000 steps, the upper fence needs s≥36,698, attaining that integer threshold at j=125,727. The lower fence needs s≥3,855, attaining that threshold at j=176,235. All 36,698 smaller parameters were tested by both first-hit rules; they agree. The last such first hit is at step **222**, uniquely at **s=15,117**. These are thresholds of sufficient inequalities; they do not say smaller s actually break the comparison.

## The surviving fraction is small but strictly positive

For each finite horizon n the parity words on this odd-slope arm occur bijectively modulo 2^n. Let p_n be the surviving fraction before the t=8s filter (divide by 8 for the joint convention). Survival implies at least b_n odd moves at the end. The ordinary binomial exponential-moment bound gives

    p_n ≤ n^n / (2^n b_n^b_n (n−b_n)^(n−b_n)).

For a lower bound choose k=ceil(n log_3 2). In any cyclic orbit of a binary word with exactly k ones, some rotation has at least jk/n ones in every prefix j: rotate after a minimum of the cumulative discrepancy. This rotation survives the symbolic wall since jk/n≥j log_3 2. An orbit has at most n words, so p_n≥C(n,k)/(n 2^n). Furthermore C(n,k)≥n^n/((n+1)k^k(n−k)^(n−k)) because k is a mode of the binomial law of parameter k/n. At n=250,000, b_n=157,732 and k=157,733. Thus the surviving fraction in the joint convention lies **strictly between 10^−3779 and 10^−3767**, with both interval endpoints certified by integer powers. This lower bound is important: the finite first-hit test still leaves classes and cannot disprove the remaining chart on its own.

## Replay
```js

function certify(N){
 const A=531441n,C=196608n,a=61118n,c=25339n,ce=(u,v)=>u>0n?(u+v-1n)/v:0n;
 let P=1n,Y=1n,b=0,lower=0n,upper=0n,atL=0,atU=0,record=[],B=[0];
 for(let j=1;j<=N;j++){
  Y*=2n;const C2=C*Y;
  while(A*P<C2){P*=3n;b++;}
  B.push(b);
  const l=ce(c*Y-a*P,A*P-C2);
  if(l>lower){lower=l;atL=j;record.push(["L",j,String(l)]);}
  if(b){
   const d=3n*(C2-A*(P/3n));
   // 3m(C2-A P/3) > (b-1)C2, integer strict
   const tgt=BigInt(b-1)*C2-c*d;
   const u=tgt<0n?0n:tgt/(C*d)+1n;
   if(u>upper){upper=u;atU=j;record.push(["U",j,String(u)]);}
  }
 }
 return {B,lower:String(lower),upper:String(upper),atL,atU,record};
}

function small(V){
 const L=BigInt(V.lower)>BigInt(V.upper)?BigInt(V.lower):BigInt(V.upper);let worst=0,r=[],bad=[];
 for(let s=0n;s<L;s++){
  let a=61118n+531441n*s,m=25339n+196608n*s,k=0,u=0,v=0;
  for(let j=1;j<V.B.length;j++){if(a%2n){a=(3n*a+1n)/2n;k++;}else a/=2n;
   if(!u&&a<m)u=j;if(!v&&k<V.B[j])v=j;
   if(u&&v)break;}
  if(u!==v||!u)bad.push([String(s),u,v]);
  if(u>worst){worst=u;r=[String(s)];}else if(u===worst)r.push(String(s));
 }
 return [String(L),worst,r,bad.slice(0,20),bad.length,V.B.at(-1)];
}

const V=certify(250000);
if(JSON.stringify([V.lower,V.upper,V.atL,V.atU,small(V)])!==
 '["3855","36698",176235,125727,["36698",222,["15117"],[],0,157732]]')throw Error("wall");
const n=250000n,b=157732n,k=157733n;
if(!(3n**(k-1n)<2n**n&&2n**n<=3n**k))throw Error("structural slope");
const D=(x)=>8n*2n**n*x**x*(n-x)**(n-x);
const top=n**n;
if(!(top*10n**3767n<D(b)&&top*10n**3779n>D(k)*n*(n+1n)))throw Error("density");

```
