# Quadratic in hubs, quasi-polynomial in multiplicity

The [fixed-hub sharp result](https://github.com/eliottcassidy2000/math/blob/6daab5213cf6d48f0e9258a1fbda77fb28f860f8/research/ramanujan_square_sum_parallel_ports_sharp_divisor_height_20261214.md) and its [logarithmic guard bank](https://github.com/eliottcassidy2000/math/blob/76d09ea1229a515d872da3c7381b7bfccf1ae7a8/research/ramanujan_square_sum_parallel_ports_logarithmic_guards_20261214.md) give the leading logarithmic height when n is fixed or n=m^{o(1)}. There is a different construction that preserves the optimal **quadratic exponent in n** uniformly while keeping controlled dependence on m:
```
H_n(m) ≤ C n² exp((2/log 2 + o(1)) log m · log log m)  as m→∞,
```
where the o(1) is independent of n. This improves the multiplicity scaling of the [fixed-center parallel-port bank](https://github.com/eliottcassidy2000/math/blob/d8ec75a306c3d339c32b564fc8e6c983dd893834/research/square_sum_subdivision_quadratic_mixed_guards_erdos_20261214.md) by choosing its center factors close together instead of taking a long initial list and its least common multiple. The leading multiplicity constant 2/log 2 is not claimed optimal in this joint bound.

## Balanced centers and one prime
Let M be the product of the first k=ceil(log₂(4m)) odd primes. The balanced-divisor argument in the fixed-hub theorem gives m different odd factors c of M in [√M exp(−Δ),√M], with Δ=O(√k log k). Write c_- and c_+ for their minimum and maximum. Let p be the least prime above 16Mn/c_-; [Bertrand](https://www.renyi.hu/~p_erdos/1932-01.pdf#page=1) gives p=O(Mn/c_-). Use the n hub labels A_i=8pMi+5, i=0,...,n−1. For i<j and any chosen c, put d=2M(j−i)/c and B=(cp−d)²−A_i. Then d is even, 0<d<p/8, and the intended roots at the two neighboring hubs are cp−d and cp+d.

The port is positive: (cp−d)²>(c−1/8)²p², and (c−1/8)²≥c/2 for c≥1. Thus this square exceeds 8pMn by the choice of p, while A_i≤8pM(n−1)+5<8pMn. All hubs are 5 mod 8, all ports 4 mod 8. Hub sums are 2 mod 8 and port sums 8 mod 16, so neither family contains an edge and the families are disjoint.

For a candidate unintended hub h, the squared root would be S=c²p²+4pM(2h−i−j)+d². Mod p its root is ±d and mod 8 its square is 1, so the root is odd. The other possible odd lifts are at odd multiples of p, offset by ±d. The next one up is (c+2)p−d; the gap of its square above S, divided by p, is
```
4(c+1)p − 4M(2h−i−j) − 2(c+2)d > 0 .
```
For c≥3 the previous positive lift is (c−2)p+d, with S above its square by p times
```
4(c−1)p + 4M(2h−i−j) − 2(c−2)d > 0 .
```
Both inequalities use |4M(2h−i−j)|<8Mn<cp/2 and d<p/8. For c=1 there is no earlier nonnegative odd lift. The only possible roots are therefore the two intended ones. Ports for different pairs cannot coincide (their hub neighborhoods differ), and for different c the smaller roots lie in disjoint intervals, so ports for the same pair are distinct too.

All labels are bounded by c_+²p²=O(n² M²(c_+/c_-)²). Now log M∼k log k and log(c_+/c_-)≤Δ=o(log M), proving the advertised form. This construction and shared CRT guards trade off the roles of the two large parameters. Neither improves the quadratic exponent when m is fixed; counting already forces that exponent on complete graphs.

## Exact test
```js
function primes(n){
 const P=[];for(let p=3;P.length<n;p+=2)if(P.every(q=>q*q>p||p%q))P.push(p);return P.map(BigInt);
}
function mod(x,m){const r=x%m;return r<0n?r+m:r;}
function inv(x,m){
 let a=mod(x,m),b=m,s=1n,t=0n;
 while(b){const q=a/b;[a,b]=[b,a-q*b];[s,t]=[t,s-q*t];}
 if(a!==1n)throw Error("inverse");return mod(s,m);
}
function isqrt(n){
 if(n<2n)return n;let a=1n<<BigInt((n.toString(2).length+1)>>1);
 for(;;){const b=(a+n/a)>>1n;if(b>=a)return a;a=b;}
}
function power(a,k,p){let r=1n;for(;k;k>>=1n,a=a*a%p)if(k&1n)r=r*a%p;return r;}
function make(n,m){
 const k=Math.ceil(Math.log2(4*m)),P=primes(k),J=BigInt(n);
 let D=[1n],M=1n;for(const p of P){D.push(...D.map(x=>x*p));M*=p;}
 const W=P[P.length-1]**BigInt(2*Math.ceil(Math.sqrt(k)));
 const F=D.filter(c=>c*c<=M&&c*c*W>=M).slice(0,m);if(F.length!==m)throw Error("balanced divisors");
 const lo=F.reduce((a,b)=>a<b?a:b),hi=F.reduce((a,b)=>a>b?a:b);
 const T=16n*M*J/lo;let p=T+1n;
 function prime(p){for(let x=2n;x*x<=p;x++)if(p%x===0n)return false;return p>1n;}
 while(!prime(p))p++;
 const A=Array.from({length:n},(_,i)=>[8n*p*M*BigInt(i)+5n,-1,-1]);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(const c of F){
   const d=2n*(M/c)*BigInt(j-i);A.push([(c*p-d)**2n-A[i][0],i,j]);
 }
 const C=hi*hi*p*p;
 if(A.some(([b])=>b<=0n||b>C))throw Error("bounds");
 return A;
}
let checks=0;
for(const n of [2,3,5,8])for(const m of [1,2,4,7,12]){
 const A=make(n,m);if(A.length!==n+m*n*(n-1)/2||new Set(A.map(x=>x[0])).size!==A.length)throw Error("inventory");
 for(let j=0;j<A.length;j++)for(let i=0;i<j;i++){
   const c=A[i][0]+A[j][0],z=isqrt(c);if((z*z===c)!==(i===A[j][1]||i===A[j][2]))throw Error("not induced");
   checks++;
 }
}
console.log({checks});
```
