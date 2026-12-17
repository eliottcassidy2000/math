# Three-register frontier for the two late length-83 vetoes

For the two named residual inverse tapes of the [length-83 ascent check](https://github.com/eliottcassidy2000/math/blob/8b5e43dd0ca7ce2b49c961506814727a0d66f2ff/research/heraclitus_collatz_third_square_join_exclusion_83_whole_initial_ascent.md), keep three separate marks on the same Pell exponent: its allowed integrality classes E, the projection of its dyadic classes to exponent modulo 2^b, and the ternary Pell-square target modulo 3^h. The [ternary-only compression](https://github.com/eliottcassidy2000/math/blob/c4fa0c28cc525d8c046879a11ca268a0c50b93a6/research/hardy-collatz-83-late-vetoes-short-ternary-registers.md) leaves two additional costs to optimize. The sharp joint thresholds are:

| Veto prime | Integrality mark E | Ternary target digits h | Dyadic exponent bits b | Allowed phases on the actual clock |
|---|---|---:|---:|---:|
| 82,241 | Necessary in this mask model | 4 | 0 | 4 |
| 139,969 | Not needed | 8 | 3 | 4 |

The second veto therefore requires neither the original integrality mask nor any dyadic exponent digit past the third. At two dyadic bits, two square phases survive among eight, even at full ternary precision. At seven ternary digits, three square phases survive even with all dyadic marks and E. For the first veto, three ternary digits leave two square phases even with all other marks, and dropping E leaves 1,522 square phases even at full available precisions. All counts include zero as a potential square. The (32,32) pair itself survives; this does not prune all length-83 tapes or prove a new inverse-length bound.

## Exact comparison

At a given precision, ballot the ternary target into exponent residue classes, then choose any compatible tuple of that class, an integrality class if retained, and one projected dyadic class. Keep the tuple only if all three pairwise gcd comparisons agree. Intersect their projections on the actual finite-prime period, and require the endpoint expression to be nonsquare on every surviving phase. This is one generalized CRT calculation, not independent pointwise tests. Since weakening any mark only increases the phase set, the boundary failures prove minimality within this three-mark model. The actual clocks are 82,242 and 34,992.

For implementing a scanner: retaining the complete projected E list is inexpensive, but it is genuinely necessary for the first late prime. The second can use the low exponent mask mod 8 alone on the binary side. This is a terminal carry test. Rejecting a whole unfinished reverse prefix still requires proving that every reachable suffix carry fails, as in the [carry compiler](https://github.com/eliottcassidy2000/math/blob/21fce16f09235e49cf9843fd1248a50dae4cd3a2/research/collatz-83-late-veto-truncated-ternary-carry-compiler.md).

```js
const v_mod=(v,n)=>(v%n+n)%n;
const v_mul=([u,v],[x,y],p)=>[v_mod(u*x+6n*v*y,p),v_mod(u*y+v*x,p)];
const v_pow=(b,e,p)=>{let z=[1n,0n];for(;e;e>>=1n,b=v_mul(b,b,p))if(e&1n)z=v_mul(z,b,p);return z;};
const v_U=[5n,2n],v_S=[1n,1n];
function v_ballot(x,h){
 const M=3n**BigInt(h),W=v_pow(v_U,6n,M);let rows=[];
 for(let r=0;r<6;r++){
  let z=v_mul(v_S,v_pow(v_U,BigInt(r),M),M),base=r%3===2?3:2,q=3n**BigInt(Math.min(base,h));
  if(v_mod(z[1]*z[1]-x,q))continue;
  let n=BigInt(r),d=6n,v_J=W;
  for(let i=base;i<h;i++){
   q*=3n;
   const z1=v_mul(z,v_J,M),cand=[z,z1,v_mul(z1,v_J,M)];
   const a=cand.findIndex(v=>!v_mod(v[1]*v[1]-x,q));
   if(a<0)throw Error("nonunique lift");
   z=cand[a];n+=BigInt(a)*d;d*=3n;v_J=v_pow(v_J,3n,M);
  }
  rows.push([n,d]);
 }
 return rows;
}
const g=(a,b)=>b?g(b,a%b):a, mod=(a,b)=>(a%b+b)%b, lcm=(a,b)=>a*b/g(a,b);
function calc(p,r) {
 let a0=1,b0=1,L=0;do{[a0,b0]=[(5*a0+12*b0)%p,(2*a0+5*b0)%p];L++;}while(a0!==1||b0!==1);const d=L;
 const isSq=new Uint8Array(p);for(let i=0;i<p;i++)isSq[i*i%p]=1;
 let a=1,b=1;const F=Number(BigInt(r.F)%BigInt(p)),A=Number(BigInt(r.A)%BigInt(p)),B=Number((BigInt(r.B)%BigInt(p)+BigInt(p))%BigInt(p)),pass=[];
 for(let i=0;i<d;i++){pass.push(isSq[F*((A*b*b%p+B)%p)%p]);[a,b]=[(5*a+12*b)%p,(2*a+5*b)%p];}
 if(a!==1||b!==1)throw Error("group bound");
 const E=[4920977179,13043710528,5666050279,12298637428],S=[23573,64920,89109,130456],N=14755320498;
 const crt=([x,m],[y,n])=>{for(let z=x;z<lcm(m,n);z+=m)if(z%n===y)return [z,lcm(m,n)]; throw Error("CRT")};
 function trial(h,z,keepE=true){
  const PH=h===0?[[0n,1n]]:v_ballot(BigInt(r.x),h), D=2**z,n=keepE?N:1,ge=g(d,n),gs=g(d,D),C=new Set();
  for(const [t,m] of PH)for(const x of (keepE?E:[0]))for(const y of S){
   const t0=Number(t),m0=Number(m),gt=g(m0,d);
   if((x-y)%g(n,D)||(x-t0)%g(n,m0)||(y-t0)%g(D,m0))continue;
   const [z,k]=crt(crt([x%ge,ge],[y%gs,gs]),[t0%gt,gt]);
   for(let e=z;e<d;e+=k)C.add(e);
  }
  return [C.size,[...C].reduce((s,e)=>s+pass[e],0)];
 }
 let minima=[];for(const K of [true,false])for(let h=0;h<=12;h++)for(let z=0;z<=17;z++){
  const [n,s]=trial(h,z,K);if(!s)minima.push([h,z,n,K]);
 }
 return {p,d,front:minima.filter(([h,z,n,K])=>!minima.some(([x,y,n2,K2])=>K===K2&&x<=h&&y<=z&&(x<h||y<z))),hRows:Array.from({length:11},(_,i)=>[i,...trial(i,17)]),near:[trial(8,2),trial(8,3),trial(8,2,false),trial(8,3,false)],dropE:trial(12,17,false)};
}
const data=[{"x":"170884336048798","F":"13728288102598653089084762463260389296","A":"51079184371333440088275164418915489432","B":"-166768661208745275374069499403009994472"},{"x":"182546676450940","F":"13728288102598653089084762463260389296","A":"51079184371333440088275164418915489432","B":"-5340846191722606774019764652577861528"}];
const a=calc(82241,data[0]),b=calc(139969,data[1]);
if(JSON.stringify([a.front,b.front])!=="[[[4,0,4,true]],[[8,3,4,true],[8,3,4,false]]]")throw Error("frontier");
```
