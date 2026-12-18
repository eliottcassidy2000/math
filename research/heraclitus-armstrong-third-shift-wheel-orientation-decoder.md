# A third-shift residue partially decodes the Armstrong twin orientation

[The exact orientation product](https://github.com/eliottcassidy2000/math/blob/a854786f44d1b4dcb392c377dc59e7c29656f4df/research/armstrong-twin-wheel-octal-sign-and-exact-product.md) says averaging over a full third-shift period retains the overall imbalance. Averaging loses a different signal: the *distribution* of the successful shifts tells which orientation was used. Choose either orientation with equal prior, choose the surviving carry parameters uniformly for that orientation, and condition a uniform third shift h on its surviving the wheel. Conditioning does not change the equal prior because in each orientation the third-shift survival probability is exactly φ(Q)/Q. The optimal decoder from h alone has accuracy between **77.573% and 77.716%** in the all-prime wheel limit. Modulo 3 alone yields exactly 75%.

## Local comparison

Write F(a,t)=a²+(at+1)² and N_p(z)=#{(a,t) mod p:F(a,t)=z}. At a≠0 the map (a,t)↦(a,at+1) is bijective onto the pairs with first entry nonzero, and a=0 contributes p instances at z=1. Thus for odd p and z≠0, writing χ for the quadratic character,

    N_p(z)=p−χ(−1)−1−χ(z)+p 1_(z=1),
    N_p(0)=(p−1)(1+χ(−1)).

These follow also by the usual norm-fiber count (split or nonsplit). If s=±2 and S_s=p²−N_p(0)−N_p(−s), the conditional law on h mod p is

    P_s(h)=[1−1_(h∉{0,s}) N_p(−h)/S_s]/(p−1).

The denominator comes from summing the numerator over h; for each surviving parameter pair precisely one residue of h is forbidden. At p=2 the laws coincide. At p=3 the plus law is uniform on {0,2}, the minus law on {0,1}. Consequently for every squarefree Q containing 3, CRT yields the exact factorization

    TV(P_+^Q,P_-^Q)=1/2 +(1/2) TV(P_+^(Q/3),P_-^(Q/3)).

This is the common h=0 mod 3 branch plus two disjoint branches. Repeated prime powers give no extra information when the sieve only asks coprimality with the wheel. With equal priors the optimal success probability is (1+TV)/2.

For p≥5 put A=p²−N_p(0), x=N_p(−2), y=N_p(2). The exact local TV is

    max(x,y) / [(p−1)(A−min(x,y))].

Indeed at h=2 the signed difference is x/[(p−1)S_-], and at h=−2 it is −y/[(p−1)S_+]; every remaining difference has sign y−x or is zero. Thus one of the two exceptional residues alone carries all of the discrepancy on its side. The octal formulas give the replay's numerator and denominator. For split p it is at most 1/(p²−3p+3), and for inert p at most (p+1)/[(p−1)(p²−p−1)]. Both are at most 2/[p(p−1)] for p≥5.

## Global certificate

Product TV is nondecreasing as prime coordinates are added, and its increment is at most the sum of their local TVs (successive coupling or the triangle inequality for product measures). The effect of omitted primes therefore converges. For p=5 alone TV=1/13; through 13 the product TV (omitting 3) is the exact fraction 197791671211/1966959918560. Through 37 it is 0.10294141589935… . The sum of the omitted TV after 37 is at most 0.005661162429, by exact ceiling arithmetic through 10^6 and the telescoping bound 2/10^6 on the rest. Inserting these into 3/4+TV(Q/3)/4 gives the stated certified decimal interval. This is a distinguishability probability, not the ratio of the two populations (whose numerical value is coincidentally nearby). The exact arithmetic below groups local residues by likelihood ratio, which preserves product TV while avoiding enumeration of all residues modulo the product.

The same conditional law applies to the [full census fixed-wheel transfer](https://github.com/eliottcassidy2000/abstract-structures/blob/30aa4d5cc198615f26c705e0d475ad32c9640587/abstract-concepts/armstrong-fixed-wheel-full-census-to-primitive-transfer.md) because its wheel-dependent carry factor is common to every h and orientation. The [fixed-shift extreme result](https://github.com/eliottcassidy2000/math/blob/5fa4fb9e10630352dc18cc5eb7b356f596cb81c6/research/armstrong-fixed-third-shift-wheel-extremes.md) can load the exceptional residues by CRT and change the likelihood ratio sharply for chosen shifts. The bound here averages optimal decisions under the conditional shift distributions; it is compatible with those extreme choices. The all-prime statement is a limit of conditional finite residue models, not a probability law for a bounded shift window or a signed estimate for actual prime triples.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function local(p){
 const N=Array(p).fill(0);for(let a=0;a<p;a++)for(let t=0;t<p;t++){let c=(a*t+1)%p;N[(a*a+c*c)%p]++;}
 let A=p*p-N[0],x=N[p-2],y=N[2],S=A-x,T=A-y,U=BigInt((p-1)*S),V=BigInt((p-1)*T);
 const groups=new Map();for(let h=0;h<p;h++){
  let f=BigInt(S-(h!==0&&h!==2?N[(p-h)%p]:0)), g=BigInt(T-(h!==0&&h!==p-2?N[(p-h)%p]:0));
  let d=gcd(f,g),k=f/d+":"+g/d;const [a,b]=groups.get(k)??[0n,0n];groups.set(k,[a+f,b+g]);
 }
 return [Array.from(groups.values()),U,V];
}
function exact(P){
 let d=1n,e=1n, loc=[];for(const p of P){const [g,a,b]=local(p);d*=a;e*=b;loc.push(g);}
 let s=0n,n=0;
 function go(i,a,b){if(i===loc.length){let x=a*e-b*d;s+=x<0n?-x:x;n++;return;}for(const [u,v] of loc[i])go(i+1,a*u,b*v);}
 go(0,1n,1n);let m=2n*d*e,k=gcd(s,m);return [Number(s)/Number(m),String(s/k),String(m/k),n];
}
for(const P of [[5],[5,7],[5,7,11,13],[5,7,11,13,17,19,23,29,31,37]])console.log(P,exact(P));
// Rigorous upper rounding of the omitted TV after p=37.
const N=1000000,composite=new Uint8Array(N+1),scale=10n**19n;
for(let p=2;p*p<=N;p++)if(!composite[p])for(let j=p*p;j<=N;j+=p)composite[j]=1;
let upper=0n;
for(let p=38;p<=N;p++)if(!composite[p]){
 const split=p%4===1, x=split?(p%8===1?p-3:p-1):p+1;
 const A=p*p-(split?2*(p-1):0), y=split?x:p-1;
 const den=BigInt(A-y)*BigInt(p-1);
 upper+=(BigInt(x)*scale+den-1n)/den;
}
console.log(String(upper));  // 56591624287374681
```
