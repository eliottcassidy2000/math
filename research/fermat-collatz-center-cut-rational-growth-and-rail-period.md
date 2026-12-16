# The widened center certificate has slope 650831/2002, not 325

Continue the [exact D=4,16,64 inventories](https://github.com/eliottcassidy2000/math/blob/14cae0279a53ba57a9e2dd5a826dab4c18f17471/research/collatz-widened-exact-center-budgets-at-4-16-64.md). This evaluates their **cut lower certificate** at all widths and identifies the exact linear term. It does not prove matching inventories at new widths.

At length 888D and distance 192D, excluding the forced 72D centers, the earlier cut proves a lower bound
```
C(D) = ceil((1872D − S(D) − B(D))/4),
```
where S is the total mask price at the mandatory centers and B sums max(0, price−4) over all other centers. On each rail:
```
S(D) = (2338/11) D + periodic correction,
B(D) = (359452/1001) D + periodic correction,
C(D) = (650831/2002) D + periodic correction.
```
A common period of all three corrections is **2,378,376**. The exact lower-bound slope exceeds 325 by **181/2002**. Thus the loss over simply repeating the D=1 center count is eventually at least linear, not just a bounded endpoint fluctuation. In contrast, rail differences in this certificate are genuinely bounded: for D=4^k, k≥2, the two rounded cut bounds differ by at most **2**. This does not replace the [18-center bound for the actual optima](https://github.com/eliottcassidy2000/math/blob/c5b45a4a593a5080390cb49fcd757d7238e68c48/research/collatz-widened-center-reflection-eighteen-boundary-centers.md).

For example the cut already gives **83224 vs 83222** at D=256, and **332893 on both rails** at D=1024. These are lower bounds only.

## Reduce 30 wrap phases to twenty center endpoints

Write the ten underlying orders as (a_i M + d_i)/b_i, using the reflected d_i on the minus rail as in the source, and use s=±1. Widened smaller order i is D(a_i M+d_i)/b_i+(1−D)s. For its j-th wrap set n=242 j a_i/b_i and use center coordinate x=P/n, rather than product P. The interval in x is
```
I_i(D) = [(D(M a_i+d_i−s b_i)+s b_i)/(242 a_i),
          (D(M a_i+d_i+(12−s)b_i)+s b_i)/(242 a_i)).
```
In particular the endpoints do not depend on j. No slope equals 31·242; for sufficiently large representative M the product cap retains exactly n<31·242. Distinct slopes cannot supply the same product there (their separation grows with M compared to the bounded offsets); the representative roots from the earlier replay satisfy these inequalities uniformly in D≥1. The intervals can still share centers. At center x with reduced denominator q, slope n supplies one distinct product exactly if q divides n and at least one strip at that slope is live. Its mask is the intersection of the live scale set with the scales owning that slope. This is also an explicit way to retain grouped capacity without enumerating products.

Only finitely many q dividing some slope occur. The endpoints partition the line into at most 19 nonempty bounded intervals of constant inventory. On an interval [l,u), count centers of reduced denominator q by counting integers coprime to q from ceil(ql) through ceil(qu)−1. Each complete residue period has phi(q) such integers. This proves that an interval with length aD+b contributes slope a·phi(q). Endpoint order is stable for D≥1, verified from the affine coefficients below. Summing these slopes against the seed price and excess price gives the displayed exact rational numbers. Every endpoint shifts by an integer when D increases by 2378376: it is the lcm of the denominators of their linear coefficients. The center counts consequently gain exactly their rational slope times that increment, and C's rounding is unchanged because 650831·2378376/2002 is integral.

The same reflection used in the [one-width census](https://github.com/eliottcassidy2000/math/blob/1b89cdf85a7ff5670f869159dac33f32a4b3c5c8/research/collatz-325-centers-reflection-and-three-boundary-exceptions.md) sends x to D(M_++M_-+12)/242−x. That translation is integral, so reduced denominators are preserved. Reversing [l,u) switches which side owns each endpoint. Thus the rail difference is computed entirely by summing, at each of the at most twenty exact endpoints, the right-side minus left-side cut contributions. For powers of four starting at k=2, 4^k modulo 2378376 has period 990 (the odd part is 297297 and the even factor is 8). The exact pairs (S_plus−S_minus, B_plus−B_minus), with counts during one period, are
```
(10,−2):  66    (−2,2): 264     (0,−6): 264
 (2,−2): 264    (8,−6):  66      (6,2):  66.
```
The sum ranges from −6 to 8, hence the two rounded center lower bounds differ by at most two. Neither reflection nor this periodic cut evaluation asserts that the cut is attainable.

## Reproducible calculation

```js
const area=function area(s){
const Z=[[1,1,0],[21,11,102],[26,11,153],[27,22,51],[126,121,51],[156,121,357],[216,121,969],[336,121,2193],[16,11,51],[36,11,255]];
const price=new Map([[3,4],[5,4],[9,2],[36,2],[48,4],[72,4],[208,4],[260,2],[386,4],[768,2]]);
const gcd=(a,b)=>b?gcd(b,a%b):a;const G=new Map();for(let i=0;i<10;i++)for(let j=1;j<=30;j++){const n=j*Z[i][0]*242/Z[i][1];if(n>=31*242)continue;G.set(n,(G.get(n)??0)|(1<<i));}
const Q=[...new Set([...G.keys()].flatMap(n=>Array.from({length:n},(_,i)=>i+1).filter(q=>!(n%q))))];const K=242n*Z.reduce((t,[a])=>t*BigInt(a)/gcd(t,BigInt(a)),1n);
const I=Z.map(([a,b,d])=>{if(s<0)d=12*(a-b)-d;return [BigInt(d-s*b)*(K/BigInt(a))/242n,BigInt(d+(12-s)*b)*(K/BigInt(a))/242n]});
if(Z.some(([a])=>K%BigInt(242*a)))throw Error("scale");
const X=[...new Set(I.flat())].sort((a,b)=>a<b?-1:a>b?1:0);let seeded=0n, bonus=0n;
for(const q of Q){
 const phi=Array.from({length:q},(_,i)=>i).filter(i=>gcd(i,q)===1).length;
 const J=[...G].filter(([n])=>n%q===0);let a=0n,b=0n;
 for(let k=0;k+1<X.length;k++){
  const l=X[k],c=X[k+1]-l;const window=I.reduce((m,[u,v],i)=>u<=l&&l<v?m|(1<<i):m,0);
  const N=J.map(([n,m])=>[n,m&window]); const p=N.reduce((t,[,m])=>t+(price.get(m)??0),0);
  if(N.some(([n,m])=>n===4752&&m===584))a+=BigInt(p*phi)*c;
  else b+=BigInt(Math.max(0,p-4)*phi)*c;
 }
 seeded+=a;bonus+=b;
}
const fmt=(a,b)=>{const d=gcd(a,b);return `${a/d}/${b/d}`;};return {S:fmt(seeded,K),B:fmt(bonus,K),C:fmt(1872n*K-seeded-bonus,4n*K),num:[String(seeded),String(bonus),String(K)]};
};
const exact=function boundary(s,D){
D=BigInt(D);
const Z=[[1,1,0],[21,11,102],[26,11,153],[27,22,51],[126,121,51],[156,121,357],[216,121,969],[336,121,2193],[16,11,51],[36,11,255]];
const price=new Map([[3,4],[5,4],[9,2],[36,2],[48,4],[72,4],[208,4],[260,2],[386,4],[768,2]]);
const M=s>0?373421865n:1536n*242n*2000n-373421865n-12n;
const gcd=(a,b)=>b?gcd(b,a%b):a,K=242n*Z.reduce((t,[a])=>t*BigInt(a)/gcd(t,BigInt(a)),1n);
const G=new Map();
for(let i=0;i<10;i++)for(let j=1;j<=30;j++){const n=j*Z[i][0]*242/Z[i][1];if(n===31*242)throw Error("cap seam");if(n<31*242)G.set(n,(G.get(n)??0)|(1<<i));}
const Q=[...new Set([...G.keys()].flatMap(n=>Array.from({length:n},(_,i)=>i+1).filter(q=>!(n%q))))];
const A=Z.map(([a,b,d])=>{if(s<0)d=12*(a-b)-d;const u=K/BigInt(242*a);return [[(M*BigInt(a)+BigInt(d-s*b))*u,BigInt(s*b)*u],[(M*BigInt(a)+BigInt(d+(12-s)*b))*u,BigInt(s*b)*u]];});
const I=A.map(row=>row.map(([a,b])=>a*D+b));const points=[...new Set(I.flat())].sort((a,b)=>a<b?-1:a>b?1:0);
let S=0n,B=0n;
const ce=(a,b)=>(a+b-1n)/b;
for(const q of Q){
const J=[...G].filter(([n])=>n%q===0),pre=[0];for(let i=0;i<q;i++)pre.push(pre.at(-1)+Number(gcd(i,q)===1));
const z=BigInt(q),rank=x=>(x/z)*BigInt(pre[q])+BigInt(pre[Number(x%z)]);
for(let j=0;j+1<points.length;j++){
 const l=points[j],u=points[j+1], mask=I.reduce((v,[x,y],i)=>x<=l&&l<y?v|(1<<i):v,0);
 const count=rank(ce(u*z,K))-rank(ce(l*z,K));if(!count)continue;
 const p=J.reduce((t,[,m])=>t+(price.get(m&mask)??0),0);
 if(J.some(([n,m])=>n===4752&&(m&mask)===584))S+=BigInt(p)*count;
 else B+=BigInt(Math.max(0,p-4))*count;
}}
const maxCross=A.flat().reduce((x,[a,b],i,arr)=>arr.reduce((y,[c,d])=>{if(a===c||!(a>c&&d>b))return y;const r=(d-b)/(a-c)+1n;return r>y?r:y;},x),1n);
return {S:String(S),B:String(B),bound:String(ce(1872n*D-S-B,4n)),period:String(K),stable:String(maxCross)};
};
const reflected=function refl(D){
D=BigInt(D);const Z=[[1,1,0],[21,11,102],[26,11,153],[27,22,51],[126,121,51],[156,121,357],[216,121,969],[336,121,2193],[16,11,51],[36,11,255]];
const price=new Map([[3,4],[5,4],[9,2],[36,2],[48,4],[72,4],[208,4],[260,2],[386,4],[768,2]]);
const K=9513504n,M=373421865n,gcd=(a,b)=>b?gcd(b,a%b):a;
const I=Z.map(([a,b,d])=>{const c=K/BigInt(242*a);return [0,12].map(h=>((M*BigInt(a)+BigInt(d+(h-1)*b))*D+BigInt(b))*c)});
const G=new Map();for(let i=0;i<10;i++)for(let j=1;j<=30;j++){const n=j*Z[i][0]*242/Z[i][1];if(n<31*242)G.set(n,(G.get(n)??0)|(1<<i));}
let S=0,B=0;for(const x of new Set(I.flat())){
 const q=Number(K/gcd(x,K)),J=[...G].filter(([n])=>n%q===0);if(!J.length)continue;
 for(const dir of [1,-1]){
 const mask=I.reduce((z,[l,h],i)=>(dir===1?l<=x&&x<h:l<x&&x<=h)?z|(1<<i):z,0);
 const p=J.reduce((t,[,m])=>t+(price.get(mask&m)??0),0);
 if(J.some(([n,m])=>n===4752&&(m&mask)===584))S+=dir*p;
 else B+=dir*Math.max(0,p-4);
 }}
return [S,B];
};
for(const s of [1,-1]){
 const a=area(s);
 if([a.S,a.B,a.C].join()!=="2338/11,359452/1001,650831/2002")throw Error(a);
 const z=exact(s,1),w=exact(s,2378377);
 if(z.stable!=="1"||w.stable!=="1"||BigInt(w.bound)-BigInt(z.bound)!==650831n*2378376n/2002n)throw Error("period");
}
for(const [D,a,b] of [[1,325,325],[4,1298,1296],[16,5198,5200],[64,20803,20803],[256,83224,83222],[1024,332893,332893]]){
 if(+exact(1,D).bound!==a||+exact(-1,D).bound!==b)throw Error(D);
}
let D=16n,H={};for(let k=0;k<990;k++){
 const x=reflected(D).join();H[x]=(H[x]??0)+1;D=D*4n%2378376n;
}
if(D!==16n||JSON.stringify(H)!=='{"10,-2":66,"-2,2":264,"0,-6":264,"2,-2":264,"8,-6":66,"6,2":66}')throw Error(H);
```
