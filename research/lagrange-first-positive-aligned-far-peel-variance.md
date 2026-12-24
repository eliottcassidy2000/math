# Sharp asymptotic first positive variance on the aligned conductor clock

The [zero-conductor theorem](https://github.com/eliottcassidy2000/each-problem/commit/e35e506eaf71a049c2a10572eecfb09b2937635c) asks how large the smallest nonzero scaled discrepancy can be. We prove that this minimum is asymptotic to 2/(q−1)^2, with exact value for some q without enumerating the clock.

Let N=q−1, U={1≤b≤N:gcd(b,q)=1}, P=lcm(U), and v=q(q+1)m. Use the cited aligned formula

    v² disc_v = Var R_m,  R_m(y)=Σ_(b∈U) (1_(y<{m/b}) + 1_(y>1−{m/b})),

with uniform y in (0,1). Endpoints have measure zero. Let B=max_(b,c∈U) lcm(b,c), η=min(1/N,2/B). Whenever the variance is positive,

    Var R_m ≥ η(1−η).

The reflected step function has rational jumps with denominators dividing members of U. Distinct boundaries are separated by at least 1/B. A constant cell and its reflection have combined length at least 2/B unless the cell is centered at 1/2. That central cell has length 1−2a for a fraction a of denominator ≤N, so if positive its length is at least 1/N. If the jump set contains the midpoint, both sides occur as reflected cells and the paired bound still applies. The end cells at 0 and 1 are paired. Every attained integer value of R with positive mass thus has mass ≥η. Choose an integer threshold with mass t between the two extreme values, 0<t<1; both t and 1−t are at least η. For independent copies, Var R=E(R−R')²/2≥t(1−t)≥η(1−η).

## Two large-prime owners attain the leading constant

Take two different odd primes p,l in U above N/2. They divide no other member of U. Put K=P/(p l), coprime to p l, and take m=Kt. Choose a in 1,…,p−1 with a l≡1 mod p and set b=(p l+1−a l)/p in 1,…,l−1. Choose t via CRT so {m/p}=a/p and {m/l}=b/l; all other fractions are zero. The two nonzero lengths sum to 1+δ where δ=1/(p l). Opposite lengths x and 1−x produce the constant 2 when added. Thus increasing one length by δ adds a unit on two strips, each of width δ. They are disjoint because the odd denominator p puts x=a/p at distance at least 1/(2p) from 1/2 and δ<1/p. The exact variance at this clock mark is

    (2/(p l))(1−2/(p l)).

If p l=B and B≥2N, this matches the lower bound; for q=8,12,14,18,20,24,… this suffices, without a clock census. In general B≤N(N−1), so the lower bound is (2−o(1))/N². By the [prime number theorem, DLMF §27.12](https://dlmf.nist.gov/27.12), two such primes can be chosen at p,l=(1−o(1))N: every fixed proportional interval ending at N contains increasingly many primes, and at most one prime >N/2 can divide q for large N. This yields the matching (2+o(1))/N² bound. The scaling v² is essential; the unscaled discrepancy can be made arbitrarily small by periodic lifts in m.

Replay: 31,155 integer-clock entries for the lower bound through q=13; 111 CRT witnesses through q=120. This concerns the aligned far peel, not unrestricted runner configurations.

```js
(() => {
const gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a/gcd(a,b)*b;
const prime=x=>x>=2&&Array.from({length:Math.floor(Math.sqrt(x))-1},(_,i)=>i+2).every(d=>x%d!==0);
function variance(U,P,m){
 const f=U.map(b=>(P/b)*(m%b));
 const S=[...new Set([0n,P,...f,...f.map(a=>P-a)])].sort((a,b)=>a<b?-1:a>b?1:0);
 let H=0n,J=0n;
 for(let i=1;i<S.length;i++){const s=S[i]+S[i-1],w=S[i]-S[i-1];let a=0n;for(const k of f)a+=BigInt(+(s<2n*k) + +(s>2n*(P-k)));H+=w*a;J+=w*a*a;}
 return J*P-H*H;
}
let ex=0,up=0,exact=[];
for(let q=3;q<=120;q++){
 const N=BigInt(q-1),U=Array.from({length:q-1},(_,i)=>BigInt(i+1)).filter(x=>gcd(x,BigInt(q))===1n),P=U.reduce(lcm,1n);
 let B=1n;for(const a of U)for(const b of U){const L=lcm(a,b);if(L>B)B=L;}
 const [num,den]=B>=2n*N?[2n,B]:[1n,N],min=num*(den-num);
 if(q<=13)for(let m=0n;m<P;m++){const v=variance(U,P,m);if(v&&v*den*den<min*P*P)throw Error("lower");ex++;}
 const ps=U.filter(x=>x*2n>N&&x>=3n&&prime(Number(x))).reverse();
 if(ps.length<2)continue;
 const [p,l]=ps,d=p*l,K=P/d;
 let a=1n;while(a*l%p!==1n)a++;
 const b=(d+1n-a*l)/p;
 let t=0n;while(K*t%p!==a||K*t%l!==b)t++;
 const v=variance(U,P,K*t);
 if(v*d*d!==2n*(d-2n)*P*P)throw Error("upper");
 if(d===B&&B>=2n*N)exact.push(q);
 up++;
}
return {ex,up,exact};
})()
```
