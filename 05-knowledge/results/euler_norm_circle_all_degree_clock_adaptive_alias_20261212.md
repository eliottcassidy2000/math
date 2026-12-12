# Decode the norm-circle degree before either recurrent clock stabilizes

The [even-degree register](hadamard_even_norm_circle_defect_exact_2adic_clock_20261212.md) and the [genus-three trace split](ramanujan_norm_circle_even_degree_defect_genus_three_split_20261212.md) combine to a global finite-precision phase decoder. For extension degree m>=2, the three defect counts modulo 2^k determine m modulo 2^(k+1), except for exactly one alias when k is odd. That alias is repaired by **one adaptive bit of a signed difference**, not by waiting for the transient to vanish.

Write m=2r+epsilon and C0,C1,C2 for the three counts. Put alpha equal to the 2-adic unit root of X²+X+2 and a=alpha². The maps
    z_even(r)=(1-a^r)/8,       z_odd(r)=(-3-alpha*a^r)/8
are isometries modulo 2^k, since v2(a-1)=3. In stable regimes their triples are respectively (z-2,-2z,z) and (z,-2z-1,z). Thus the recurrent joint register visits exactly 2^(k+1) different triples in a full joint period.

## Exact decoder with no assumption on starting degree

First read epsilon=C1 mod 2. For odd m the outside terms are equal; for even m their difference is even. The total count is 2^(m-1)-1 at odd m and 2^(m-1)-2 at even m, so this middle-bit test is exact for m>=2. Degree one is excluded: its zero triple also occurs at degree two.

* **Odd:** Compute s=2C2+C1+1 modulo 2^k, which is exactly 2^(m-1) mod 2^k. If s is nonzero its valuation gives m-1 directly. Otherwise m-1>=k. The odd outside count equals z_odd(r) plus 2^m(1-alpha^(-m))/8; this correction has valuation m-1 since alpha is 5 mod 8 and m is odd. Thus invert z_odd(r)=C2 modulo 2^k to read r.
* **Even:** Compute D=C0-C2+2 modulo 2^k. The exact integer identity is D=-(-2)^r. If D is nonzero, v2(D)=r gives the degree directly. Otherwise r>=k. For k even every such r is already stable, so invert z_even(r)=C2. For k odd the only potentially unstable r is r=k. At that degree the two outside counts are each displaced by exactly 2^(k-1) modulo 2^k (the ordinary correction is already zero), and the middle count is unchanged at this precision. By the isometry, this produces exactly the stable triple of r congruent to k+2^(k-1) modulo 2^k.

Thus if the stable inverse in the even, odd-k case is *not* that one aliased phase, no additional read is needed. If it is, read bit k of the exact D. That bit is one precisely at r=k in this branch; at r>=k+1 it is zero. It separates the alias. The bit really is necessary for a universally correct decoder at odd k: at precision k the two phases give identical triples, not just identical one-dimensional marginals.

The transient is therefore useful information. In the even branch its valuation is a direct degree certificate, and in the odd branch the total sum serves the same role. Only the single boundary alias needs more precision.

## Exact recurrence replay

The unit root is found modulo 2^(k+3) by its defining congruence; the table of phase inverses is then built at finite precision. The replay checks 32,916 degree/precision cases through k=12, including 19 queries of the extra bit. In the recurrence audit the extra bit is computed independently from the next precision in the count difference.

```js
const result=(()=>{

function audit(k){
 const P=1<<k,mod=P<<4,mask=mod-1,small=(P<<3)-1,R=k+(k&1);
 let alpha=1;for(let a=1;a<mod;a+=2)if(((a*a+a+2)&mask)===0){alpha=a;break;}
 const a=(alpha*alpha)&mask;
 const even=new Map(),odd=new Map();let x=1;
 for(let r=0;r<P;r++){even.set(((1-x)&small)>>3,r);odd.set(((-3-alpha*x)&small)>>3,r);x=(x*a)&mask;}
 const alias=((k+(P>>1))&(P-1));let p=1;const T=[-1,-2,2,0].map(s=>[s,2,s&mask]);let checks=0,extra=0;
 for(let m=0;m<=4*P+2*R;m++){
  if(m>=2){
   const [a,b,c,d]=T.map(x=>x[1]),g=m%2?1:3,N=p-1-g,H=-d-1-(m%2?-g:g),J=-a-b-c-g;
   const C=[(N+2*H+J),(2*(N-J)),(N-2*H+J)].map(v=>(v&mask)>>3),[C0,C1,C2]=C.map(x=>x&(P-1));
   if((C1&1)!==(m&1))throw Error("parity");
   let r,amb=false;
   if(m%2){
    const z=(2*C2+C1+1)&(P-1);
    if(z){let v=0;for(let y=z;y%2===0;y>>=1)v++;r=v>>1;}
    else r=odd.get(C2);
   }else{
    const z=(C0-C2+2)&(P-1);
    if(z){let v=0;for(let y=z;y%2===0;y>>=1)v++;r=v;}
    else {
     r=even.get(C2);
     if(k%2&&r===alias){amb=true;extra++;if((C[0]-C[2]+2)&P)r=k&(P-1);}
    }
   }
   if(r!==((m>>1)&(P-1)))throw Error([k,m,r,amb]);
   checks++;
  }
  for(const r of T)[r[1],r[2]]=[r[2],(r[0]*r[2]-2*r[1])&mask];
  p=(p<<1)&mask;
 }
 return [checks,extra];
}
return Array.from({length:12},(_,k)=>audit(k+1)).reduce(([a,b],[x,y])=>[a+x,b+y],[0,0]);
})();
if(String(result)!=="32916,19")throw Error(String(result));
console.log(result);
```
