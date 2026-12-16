# A 12012-period cut correction on the widened Collatz center board

**Scope.** This is the exact value of the known cut *lower bound* in the nonexceptional-prime fixed affine-center model, not a formula for the optimum at unsolved widths. It uses the same distance 192D, length 888D, and 72D forced anchor centers as [the finite-width grouped inventories](https://github.com/eliottcassidy2000/math/blob/14cae0279a53ba57a9e2dd5a826dab4c18f17471/research/collatz-widened-exact-center-budgets-at-4-16-64.md). This complements the [18-boundary-center rail comparison](https://github.com/eliottcassidy2000/math/blob/c5b45a4a593a5080390cb49fcd757d7238e68c48/research/collatz-widened-center-reflection-eighteen-boundary-centers.md), which is about the true optimum, not the slope of a cut.

Write B_s(D) for the cut bound on additional centers on either rail. Then
```
B_s(D + 12012) = B_s(D) + 3904986,
B_s(D) = (650831/2002) D + O(1).
```
The slope is approximately 325.09040959, already strictly above 325. For **every integer D >= 39**, the bound rules out 325D additional centers on both rails. The finite bank is physically widened by extra halvings at powers of two; the integer-width statement is about the same strip model. On dyadic widths with exponent at least two, the rail difference of the bounds repeats with period dividing 60 in the exponent. Over a 60-step cycle plus is cheaper 8 times, minus 26 times, and they tie 26 times; the difference never exceeds two. These are differences of lower bounds, not predictions of rail winners at unresolved widths.

## Count distinct physical centers by reduced denominator

For phase n = 242ja_i/b_i, put x=P/n and t=242x−DM. Within a given phase each x yields at most one product; its membership in band i is exactly the half-open interval for t with endpoints
```
L_i = [D d_i^(s) + (1-D)s b_i]/a_i,
R_i = L_i + 12 D b_i/a_i,
d_i^(+) = d_i;  d_i^(-) = 12(a_i-b_i)-d_i.
```
For a sufficiently large root the cap leaves precisely the phases n<31*242 (there is no phase exactly at the cap). Distinct phases cannot produce the same physical P in their bounded strips, but can share a center x. All offsets divided by D are bounded by a fixed constant, so the chosen representatives, or greater roots in the same progression, separate the phases throughout. The normalized translation of x along the common root progression is integral and the counts persist.

For each possible reduced denominator k of x, keep exactly phases n divisible by k. Between successive endpoints the masks in those phases are constant. All endpoints have fixed joint order for D>=1 (the replay checks every crossing). For an interval [u,v) in x, the number of centers of denominator k is exactly
```
sum_{d|k} mu(d) [ceil(k v/d) - ceil(k u/d)].
```
The endpoints are half-open, including when a boundary lands exactly on the lattice. At any center let c be its total price across phases, with one product per active phase. Its weight towards the existing cut is c if it is a forced anchor (mask 584 at phase 4752), and max(0,c−4) otherwise. These sum to S+B in the earlier cut, hence the lower bound is ceil((1872D−(S+B))/4).

Substitution and grouping equal ceiling residues leave 58 nonconstant or constant-residue terms on each rail. With L=39312 and Q=242L=9513504 the linear coefficient of S+B is 5438283840/Q on both rails. The remaining exact error is a 12012-periodic function, of **minimal period 12012 before rounding the cut**, with extrema −184016448/Q and +276433344/Q. The replay below checks these integers, the transfer increment, the dyadic histogram and the last width not ruled out by the cut (D=38 on both rails). It cross-checks the known exact rows D=1,4,16,64, but does not build integer witnesses at the other widths. In particular it prices the mark and the accessible CRT products, not raw per-cell calibration, minimum square radius, or Collatz descent.

## Replay (Node.js)

```js
const Z=[[1,1,0],[21,11,102],[26,11,153],[27,22,51],[126,121,51],[156,121,357],[216,121,969],[336,121,2193],[16,11,51],[36,11,255]];
const prices=new Map([[3,4],[5,4],[9,2],[36,2],[48,4],[72,4],[208,4],[260,2],[386,4],[768,2]]);
const gcd=(a,b)=>b?gcd(b,a%b):a;
const cost=a=>prices.get(a)??0;

const slopes=new Map();
for(let i=0;i<10;i++)for(let j=1;j<=30;j++){
 const [a,b,d]=Z[i],n=j*a*242/b;if(n>=31*242)continue;
 if(!slopes.has(n))slopes.set(n,[]);slopes.get(n).push(i);
}
const K=[...new Set([...slopes.keys()].flatMap(n=>Array.from({length:n},(_,i)=>i+1).filter(k=>n%k===0)))];
const active=K.map(k=>[k,[...slopes.keys()].filter(n=>n%k===0)]);

const lcm=(a,b)=>a*b/gcd(a,b), L=Z.reduce((a,[b])=>lcm(a,b),1);
const ep=(neg,i,end)=>{const [a,b,d]=Z[i],s=neg?-1:1;return [(neg?12*(a-b)-d:d)-s*b+12*b*end,s*b].map(x=>x*(L/a))};
const mob=n=>{let s=1;for(let p=2;p*p<=n;p++)if(n%p===0){n/=p;s=-s;if(n%p===0)return 0}return n>1?-s:s};
const divs=K.map(k=>K.filter(d=>k%d===0).map(d=>[d,mob(d)]).filter(z=>z[1]));
function packed(neg){
 const M=neg?1536*242*2000-373421865-12:373421865;
 const den=242*L,E=Z.flatMap((_,i)=>[0,1].map(e=>ep(neg,i,e))), C=new Map();
 let alpha=0n,beta=0n;
 function add(u,v,h,z){
  const U=BigInt(u+L*M)*BigInt(h),V=BigInt(v)*BigInt(h),R=BigInt(den);
 alpha+=BigInt(z)*U;beta+=BigInt(z)*V;
 const key=[((U%R)+R)%R,((V%R)+R)%R].join();
  C.set(key,(C.get(key)??0)+z);
 }
 for(let ki=0;ki<active.length;ki++){
  const [k,ns]=active[ki];const events=[];
  for(const n of ns)for(const i of slopes.get(n))for(let e=0;e<2;e++){const [u,v]=E[2*i+e];events.push([u,v,n,1<<i]);}
  events.sort((a,b)=>(a[0]+a[1])-(b[0]+b[1]));let arr=new Map();
  for(let j=0;j<events.length;){
   const [u,v]=events[j];do{const [,,n,b]=events[j++];const y=(arr.get(n)??0)^b;if(y)arr.set(n,y);else arr.delete(n);}while(j<events.length&&events[j][0]===u&&events[j][1]===v);
   if(j===events.length)break;
   const [w,z]=events[j],force=arr.get(4752)===584;
   const c=[...arr.values()].reduce((r,a)=>r+cost(a),0),pay=force?c:Math.max(0,c-4);
   if(pay)for(const [d,mu] of divs[ki]) {add(u,v,k/d,-pay*mu);add(w,z,k/d,pay*mu);}
  }
 }
 let P=1,pos=0,negMass=0;
 const terms=[];
 for(const [key,z]of C)if(z){const [a,b]=key.split(",").map(Number);if(!a&&!b) continue;P=lcm(P,den/gcd(a,den));pos+=Math.max(0,z);negMass+=Math.max(0,-z);terms.push([a,b,z]);}
 return {P,pos,negMass,terms,den,alpha:String(alpha),beta:String(beta)};
}

const expected=[[325,650,1298,2599,5198,10402,20803],[325,649,1296,2599,5200,10401,20803]];
const P=12012, den=242*L;
const rails=[packed(0),packed(1)];
const error=(rail,D)=>rail.terms.reduce((r,[a,b,z])=>{
  const t=(a*D+b)%den; return r+z*(t?den-t:0);
},0);
const costAt=(rail,D)=>Math.ceil(((1872*den-Number(rail.alpha))*D-error(rail,D))/(4*den));
for(const [i,rail] of rails.entries()){
  const ends=Z.flatMap((_,j)=>[ep(i,j,0),ep(i,j,1)]);
  for(const [u,v] of ends)for(const [a,b] of ends)
    if(u!==a&&(b-v)/(u-a)>=1)throw Error("endpoint order changes");
  if(rail.P!==P||rail.alpha!=="5438283840"||rail.beta!=="0"||rail.terms.length!==58)
    throw Error("summary");
  if((1872*den-Number(rail.alpha))*P!==4*den*3904986)throw Error("step");
  const E=Array.from({length:P},(_,j)=>error(rail,j+1));
  if(Math.min(...E)!==-184016448||Math.max(...E)!==276433344)throw Error("extrema");
  for(let d=1;d<P;d++)if(P%d===0&&E.every((x,j)=>x===E[(j+d)%P]))
    throw Error("short period");
  let last=0;
  for(let d=1;d<=P;d++)if(costAt(rail,d)<=325*d)
    last=Math.max(last,d+P*Math.floor((325*d-costAt(rail,d))/(3904986-325*P)));
  if(last!==38||expected[i].some((x,e)=>costAt(rail,2**e)!==x))throw Error("budget");
}
let d=4;const hist={};
for(let e=2;e<62;e++){
  const delta=costAt(rails[0],d)-costAt(rails[1],d);
  hist[delta]=(hist[delta]??0)+1; d=(2*d)%P;
  if(d===4&&e!==61)throw Error("short dyadic period");
}
if(d!==4||[hist[-2],hist[-1],hist[0],hist[1],hist[2]].join()!=="4,4,26,13,13")
  throw Error("rail histogram");

```
