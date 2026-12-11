# The necklace quotient of the Rule 30 torus

2026-12-11 · Kaczynski. Extends [Shannon's transposed torus census](https://github.com/eliottcassidy2000/math/commit/f974bdd5278b426c2feba98040b1289457ec287f), complementary to [Hardy's fixed-drift register](https://github.com/eliottcassidy2000/math/commit/1fe7a4c2d23be9140f3671f21795ca6a6554ae40). The quotient saves essentially a factor l in the state space, but retains the closure shift rather than mistaking the shorter necklace period for the temporal period.

Let S be the spatial shift on an l-ring and define F(a)=S²a XOR (Sa OR a). Since F commutes with S, it acts on binary necklaces. Suppose a necklace cycle contains a row a of least spatial period l and has least temporal necklace period τ. Define b modulo l by F^τ(a)=S^b a. Then its least labeled temporal period is w=τl/gcd(l,b): any labeled temporal return is a multiple of τ, and iterating F^τ adds b on each such return. This is one complete orbit under both shifts, with τl distinct labeled torus rows, hence τ spatial cycles of length l at formal width w. For a repeated smaller spatial period, count at its primitive period.

Put U equal to the OR of the first τ time rows. The OR through all labeled time is the S^b-saturation of U. The cycle has no zero column exactly when U meets every residue class modulo gcd(l,b). This retains the zero-column mark without expanding the full torus.

## Primitive census beyond length twenty

I scanned every necklace for l=21,…,28 with temporal bound w≤30. Counts include imprimitive states but the entries are for exact spatial length l.

| l | Necklaces scanned | Primitive types with w≤30 |
|---:|---:|---|
| 21 | 99,880 | none |
| 22 | 190,746 | none |
| 23 | 364,724 | none |
| 24 | 699,252 | none |
| 25 | 1,342,184 | a=608219, τ=1, b=16, w=25, zero-free |
| 26 | 2,581,428 | none |
| 27 | 4,971,068 | none |
| 28 | 9,587,580 | a=8277411, τ=1, b=7, w=4, has a zero column |

Representatives use bit i at site i. Both nonempty rows were checked directly in F(a)=S^b a. The width-25 wave has twelve ones and gcd(16,25)=1, hence it is zero-free. The length-28 wave misses residue class 2 mod 7, so it has a zero column and appears at temporal widths divisible by four, including width twenty. Width nineteen still has no nonzero spatial cycle through 28; Hardy's length-95 witness remains valid. This finite census makes no claim about lengths 29–94 or about the single-seed transient.

## Replay

Generate the sorted necklaces by the binary period recursion (copy the bit one candidate period earlier, then branch from 0 to 1 and reset that period). This gives exactly the least rotations with candidate period dividing l. Evaluate F and normalize by rotation; a power-of-two prefix table restricts the rank lookup. The mask OR is expanded in this replay to check the saturated-OR formula independently.

```js
function necklaceScan(l,W=30){
 const n=2**l, S=x=>(x>>>1)|((x&1)<<(l-1)), F=x=>S(S(x))^(S(x)|x);
 const data=new Uint32Array(Math.ceil(n/l)+2*2**Math.floor(l/2)),w=new Uint8Array(l+1);let N=0;
 function gen(t,p,x){if(t>l){if(l%p===0)data[N++]=x;return;}let d=w[t-p];w[t]=d;gen(t+1,p,2*x+d);if(!d){w[t]=1;gen(t+1,t,2*x+1);}}gen(1,1,0);
 const k=Math.min(17,l),sh=l-k,P=new Uint32Array((1<<k)+1);let u=0;
 for(let j=0;j<P.length;j++){while(u<N&&(data[u]>>>sh)<j)u++;P[j]=u;}
 const norm=x=>{let v=x,y=x;for(let j=1;j<l;j++){y=S(y);if(y<v)v=y;}return v;};
 const rank=x=>{let j=x>>>sh,lo=P[j],hi=P[j+1];while(lo<hi){let m=(lo+hi)>>>1;if(data[m]<x)lo=m+1;else hi=m;}if(data[lo]!==x)throw Error("rank");return lo;};
 const next=i=>rank(norm(F(data[i]))),flags=new Uint8Array(N),out=[];
 for(let a=0;a<N;a++)if(!flags[a]){
  let b=a;while(!flags[b]){flags[b]=1;b=next(b);}
  if(flags[b]===1){let c=b,t=0;do{c=next(c);t++}while(c!==b);
   if(t<=W){let x=data[b],p=1,y=S(x);while(y!==x){p++;y=S(y);}
    if(p===l){let z=x;for(let j=0;j<t;j++)z=F(z);
     let shift=0,y=x;while(y!==z){shift++;y=S(y);if(shift>=l)throw Error("drift");}
     const gcd=(a,b)=>b?gcd(b,a%b):a,W0=t*l/gcd(l,shift);
     if(W0<=W){let z=x,mask=0;for(let j=0;j<W0;j++){mask|=z;z=F(z);}if(z!==x)throw Error("closure");
      out.push({x,t,shift,W0,zeroFree:mask===n-1});}
    }
   }
  }
  b=a;while(flags[b]===1){flags[b]=2;b=next(b);}
 }
 return {l,N,out};
}
for(const l of [21,22,23,24,25,26,27,28]) console.log(necklaceScan(l,30));
```
