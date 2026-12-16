# The widened CRT-center price certificate has exact period 30 on powers of four

The [integer inventories for widening 4, 16, and 64](https://github.com/eliottcassidy2000/math/blob/14cae0279a53ba57a9e2dd5a826dab4c18f17471/research/collatz-widened-exact-center-budgets-at-4-16-64.md) show the 325-center optimum does not scale linearly. Its **lower-bound certificate**, however, has an exact quasi-linear law. On either rail the leading price of new centers is

    (650831/2002) D = (325 + 181/2002) D.

For D=4^k, the difference between the certified integer lower bound and ceil(650831D/2002) repeats every **30 exponents**, with explicit offsets between −5 and 0. For example D=256 gives lower bounds **83,224 plus / 83,222 minus**; D=1024 gives **332,893 on both**. I do not claim that these new lower bounds have matching integer inventories. Same meaning of “center” and same exclusion of the 72D mandatory centers as the prior certificate.

## Count denominator classes, not individual products

A wrap phase is specified by the integer n=242j a_i/b_i. The normalized center for a product P is P/n. As before the lowest-order root is M, the shift sign is s, and the smaller affine order is D(a_i M+d_i)/b_i+(1−D)s. Subtract the integer D floor(M/242) from every center. Its fractional denominator is unchanged, and for each vertex i its active interval is

    [ (D[(M mod 242) a_i+d_i−s b_i]+s b_i)/(242 a_i),
      that endpoint + 12D b_i/(242 a_i) ).

These interval endpoints are independent of j once products are expressed as centers. The minus rail uses the reflected d_i and s=−1. All retained slopes have n<31·242. At large root the different slope groups do not overlap in product coordinates and each retained group is within the product cap. No phase occurs at the cap itself.

Cut the normalized line at the 20 interval endpoints. Within each half-open piece, a center whose reduced denominator is e supports exactly the wrap phases n divisible by e; within a phase it picks up the mask of currently active vertices. Each center lists one product per such phase, usable once. Its mandatory status is exactly whether n=4752 appears with mask 584. For R=[l,h), the exact number of centers of reduced denominator e is

    ∑_(f|e) μ(e/f) [ceil(f h) − ceil(f l)].

This is just inclusion–exclusion on the denominators of all rational points of the lattice (1/e)Z. Weight each count by the total stock price if mandatory, or by max(0,price−4) otherwise, to compute S and B from the source inequality. The algorithm enumerates only denominator types and interval endpoints, independently of D.

## Periods and slopes

On both rails the endpoint order is stable for D≥1; compare the affine slopes, using intercepts at ties, and check D=1. Thus S and B are finite sums of ceilings of affine rational forms. After pulling integer affine parts out of each ceiling, collect equal pairs (fractional slope, fractional intercept). The remaining slope denominators have lcms 99 for S and 36036 for B on both rails; the respective asymptotic slopes are 2338/11 and 359452/1001. Consequently replacing D by D+36036 adds exactly 650831·18 to ceil((1872D−S−B)/4), and the discrepancy from ceil(650831D/2002) is unchanged. Since 36036=4·9009 and 4 has order 30 modulo 9009, the powers-of-four sequence is periodic in k≥1. This is a recurrence for the lower certificate, not an assumption of eventual periodicity of the optimal integer designs.

```js
const Z=[[1,1,0],[21,11,102],[26,11,153],[27,22,51],[126,121,51],[156,121,357],[216,121,969],[336,121,2193],[16,11,51],[36,11,255]];
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a,lcm=(a,b)=>a/gcd(a,b)*b;
const mod=(x,y)=>(x%y+y)%y, ceil=(x,y)=>x>=0n?(x+y-1n)/y:x/y;
const divs=n=>{let v=[];for(let d=1;d*d<=n;d++)if(n%d===0){v.push(d);if(d*d!==n)v.push(n/d);}return v};
const mu=n=>{let s=1;for(let p=2;p*p<=n;p++)if(n%p===0){n/=p;s=-s;if(n%p===0)return 0}return n>1?-s:s;};
const P=new Map();
for(let i=0;i<10;i++)for(let j=1;j<=30;j++){
 const [a,b]=Z[i],n=j*a*242/b;if(!Number.isInteger(n))throw Error("phase");
 if(n===7502)throw Error("cap boundary");if(n>7502)continue;
 P.set(n,[...(P.get(n)??[]),i]);
}
const H=new Map(), W=new Map([[3,4],[5,4],[9,2],[36,2],[48,4],[72,4],[208,4],[260,2],[386,4],[768,2]]);
for(const [n,L] of P)for(const d of divs(n)) H.set(d,[...(H.get(d)??[]),[n,L]]);
const Q=Z.reduce((u,[a])=>lcm(u,242n*BigInt(a)),1n);
const cmp=([a,b],[c,d])=>a<c?-1:a>c?1:b<d?-1:b>d?1:0;
function series(neg){
 const s=neg?-1n:1n,M=neg?1536n*242n*2000n-373421865n-12n:373421865n,r=M%242n;
 const L=Z.map(([a,b,d])=>{
  const h=Q/(242n*BigInt(a)), x=h*(r*BigInt(a)+BigInt(neg?12*(a-b)-d:d)-s*BigInt(b)),y=h*s*BigInt(b);
  return [[x,y],[x+12n*BigInt(b)*h,y]];
 });
 const ep=[...new Map(L.flat().map(e=>[e.join(),e])).values()].sort(cmp);
 const F=[new Map(),new Map()], lin=[0n,0n], con=[0n,0n];
 for(let i=0;i+1<ep.length;i++){
  const l=ep[i],h=ep[i+1];
  if(l[0]+l[1]>h[0]+h[1])throw Error("endpoint order at one");
  const on=L.map(([a,b])=>cmp(a,l)<=0&&cmp(l,b)<0);
  for(const [d,rows] of H){
   let c=0,seed=false;
   for(const [n,J] of rows){let a=0;for(const j of J)if(on[j])a|=1<<j;
    c+=W.get(a)??0;if(n===4752&&a===584)seed=true;}
   if(!seed&&c<=4)continue;
   const j=seed?0:1,w=seed?c:c-4;
   for(const e of divs(d))for(const [point,sgn] of [[l,-1],[h,1]]){
    const m=BigInt(sgn*mu(d/e)*w);if(!m)continue;
    const x=BigInt(e)*point[0],y=BigInt(e)*point[1],a=mod(x,Q),b=mod(y,Q),key=[a,b].join();
    lin[j]+=m*(x-a)/Q;con[j]+=m*(y-b)/Q;
    F[j].set(key,(F[j].get(key)??0n)+m);
   }
  }
 }
 const out=F.map((f,j)=>{
  let per=1n,rate=Q*lin[j];
  for(const [key,w] of f)if(w){
   const [a,b]=key.split(",").map(BigInt);
   per=lcm(per,Q/gcd(Q,a));rate+=w*a;
  }
  return {per,rate,at:D=>lin[j]*D+con[j]+[...f].reduce((s,[key,w])=>{
   const [a,b]=key.split(",").map(BigInt);return s+w*ceil(a*D+b,Q);
  },0n)};
 });
 if(out[0].per!==99n||out[1].per!==36036n||out[0].rate*11n!==Q*2338n||
    out[1].rate*1001n!==Q*359452n)throw Error("symbolic periods or slopes");
 return D=>ceil(1872n*D-out[0].at(D)-out[1].at(D),4n);
}
const plus=series(false),minus=series(true), residues=[[-3,-5],[-4,-2],[-3,-3],[0,-2],[0,0],[-2,-2],[-3,-3],[-5,-5],[-4,-4],[0,-2],[-3,-3],[-2,0],[-3,-5],[-3,-3],[-2,-2],[-1,-3],[-2,0],[-1,-1],[-3,-5],[-2,-2],[-3,-3],[0,0],[-2,-2],[-2,-2],[-2,-4],[-4,-4],[-3,-1],[-1,-3],[-2,-2],[0,0]];
for(let j=0;j<30;j++){
 const D=4n**BigInt(j+1),b=ceil(650831n*D,2002n);
 if(Number(plus(D)-b)!==residues[j][0]||Number(minus(D)-b)!==residues[j][1])throw Error("powers");
}
const bounds=[[1,325,325],[4,1298,1296],[16,5198,5200],[64,20803,20803],[256,83224,83222],[1024,332893,332893]];
for(const [d,a,b] of bounds)if(plus(BigInt(d))!==BigInt(a)||minus(BigInt(d))!==BigInt(b))throw Error("bounds");
```
