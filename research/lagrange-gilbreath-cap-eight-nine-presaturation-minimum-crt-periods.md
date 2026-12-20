# Threefold Gilbreath guard periods before head saturation

The [cap-eight/nine saturation card](https://github.com/eliottcassidy2000/abstract-structures/blob/a1af72a03d22fe26112e0510943c6a64aecdcd6d/abstract-concepts/gilbreath-guard-saturation-cap-eight-nine-and-nonmonotone-extension.md) shows that the two longest shapes cannot attain the independent small-prime capacities at load three. [The minimum-product argument for saturated heads](https://github.com/eliottcassidy2000/math/blob/0e2a4d063aed7c00732dc7f2e0da54e546e46f81/research/heraclitus-gilbreath-robust-guard-minimum-crt-product.md) does not apply directly. Even so, both minimum products include every useful head prime.

| Half-gap cap | Span | Number of useful head primes | Independent tail baseline | Actual minimum tail size with all heads | Last prime | Next period / minimum |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 312 | 35 | 147 | 148 | 1097 | 1103/1097 |
| 9 | 330 | 37 | 153 | 156 | 1181 | 1187/1181 |

Each optimum is the product of 2, all useful head primes, and the first indicated number of primes greater than half the span. Its runner-up changes just the last prime to the next. The board and optimum are unchanged by reflection. These are exact *threefold CRT guards*, neither necessary certificates for actual prime windows nor witnesses of occurrence.

## Why the finite omission test suffices

A hole is a skipped even offset from the odd start. A head prime p is one at most half the span, and c_p is the maximum number of holes hit by a residue class avoiding the marks. Useful means c_p>0. A tail prime may hit any one chosen hole and cannot hit two. If a head assignment has useful capped coverage C=sum_h min(3,load(h)), let its loss L=sum_p c_p−C, summing c_p over all useful heads, even omitted ones. It requires exactly T+L tail guards at minimum, with T=3 times the hole count minus sum_p c_p. Capping is essential: a fourth guard on a hole may exist but cannot pay for a different hole.

With all heads included the minimum loss d is 1 and 3, respectively, by the exact search below. Omitting heads cannot lower loss, since one may restore arbitrary safe classes and capped coverage cannot decrease. Every useful head here has capacity at least two, so omitting j heads costs at least 2j in loss. If L≥d+j, the omitted heads are replaced by at least j more tail primes than the all-head optimum, each greater than any head. In fact the ratio to the minimum then exceeds the single last-prime swap ratio, even for j=1, because the first extra tail prime is the same numerator but an omitted head is smaller than the incumbent last tail prime. Adding useless heads never improves the product and costs a factor of at least three.

For cap eight, 2j≥d+j for every j≥1. For cap nine, only (j,L)=(1,3) and (2,4) need testing, since L≥d and L≥2j. The exact test rules out all 22 single omissions of capacity ≤3 and all 120 double omissions of total capacity ≤4 at those losses. Thus omitting heads cannot improve even the runner-up. With all heads present, the first T+d tails are uniquely cheapest, and the one-prime exchange is uniquely next; adding a tail rather than swapping one costs more.

## Standalone JavaScript replay

A, B and C store the holes with at least one, two and three hits. The immediate clipped loss from adding a mask is its missing capacity plus the number of its holes already in C. That quantity can only grow when other primes are placed, so the sum of current per-prime minima is a valid pruning bound. The search returns either a residue witness or an exhaustive rejection.
~~~js
function data(w){
 const Z=[0];for(const g of w)Z.push(Z.at(-1)+2*+g);const H=Z.at(-1),holes=Array.from({length:H/2-1},(_,i)=>2*i+2).filter(b=>!Z.includes(b));
 const P=Array.from({length:5000},(_,p)=>p).filter(p=>p>2&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,j)=>j+2).every(d=>p%d));
 const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
 const D=P.filter(p=>2*p<=H).map(p=>{const G=Array.from({length:p},(_,r)=>r).filter(r=>Z.every(b=>b%p!==r)).map(r=>({r,m:holes.reduce((a,b,i)=>b%p===r?a|1n<<BigInt(i):a,0n)})).filter(x=>x.m);const c=Math.max(0,...G.map(x=>pop(x.m)));return {p,c,L:G.map(x=>({...x,d:c-pop(x.m)})).sort((a,b)=>a.d-b.d)};}).filter(x=>x.c);
 return {D,H,holes,Z,P}
}
function search(D,limit){
 let nodes=0;
 const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
 function f(order,A,B,C,b,R){
  nodes++;if(!order.length)return R;
  let low=0,best=-1,qs,bs=Infinity,bc=-1;
  for(let k=0;k<order.length;k++){
   const ds=order[k],s=[];let min=Infinity;
   for(const o of ds.L){if(o.d>b)break;let d=o.d+pop(C&o.m);if(d<=b){s.push({...o,cost:d});if(d<min)min=d;}}
   low+=min;if(low>b)return null;
   if(s.length<bs||(s.length===bs&&ds.c>bc)){best=k;qs=s;bs=s.length;bc=ds.c;}
  }
  let p=order[best].p,next=order.filter((_,j)=>j!==best);
  qs.sort((a,b)=>a.cost-b.cost||pop(B&a.m)-pop(B&b.m)||pop(A&a.m)-pop(A&b.m));
  for(const {r,m,cost} of qs){const out=f(next,A|m,B|(A&m),C|(B&m),b-cost,[...R,[p,r,cost]]);if(out)return out;}return null;
 }
 return [f(D,0n,0n,0n,limit,[]),nodes];
}
for(const [w,d,jmax,tail,next] of [
 ["373218487848762678151815187848",1,0,1097,1103],
 ["3732184878487626781518151878489",3,2,1181,1187]]) {
 const x=data(w),D=x.D,n=x.holes.length;
 if(D.some(o=>o.c<2)||search(D,d-1)[0]||!search(D,d)[0])throw Error("head");
 const T=3*n-D.reduce((a,o)=>a+o.c,0);
 const P=x.P.filter(p=>2*p>x.H);
 if(P[T+d-1]!==tail||P[T+d]!==next)throw Error("tail");
 if(jmax){
  const counts=[0,0];
  for(let i=0;i<D.length;i++)for(let j=-1;j<i;j++){
   const omit=j<0?[D[i]]:[D[j],D[i]], k=omit.length;
   const b=d+k-1-omit.reduce((a,o)=>a+o.c,0);
   if(b<0)continue; counts[k-1]++;
   if(search(D.filter(o=>!omit.includes(o)),b)[0])throw Error("omission");
  }
  if(String(counts)!=="22,120")throw Error("coverage of exclusions");
 }
 console.log(x.H,n,D.length,T,d,tail,next,search(D,d)[0]);
}
~~~
