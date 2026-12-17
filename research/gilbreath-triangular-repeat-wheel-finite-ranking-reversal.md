# Triangular returns reverse their least-wheel ranking at 48 and 96 signs

Use the two reflected optimal carriers in the [span-49 triangular envelope](https://github.com/eliottcassidy2000/math/blob/533327b94c8f80835082f837e4af66a52675def9/research/gilbreath-triangle-span49-optimal-admissible-supersets.md). The moving-circle method has two different quantifiers, as laid out in [the mandatory-prime calculation](https://github.com/eliottcassidy2000/math/blob/d56d2f55caedb49a61466675c8aded1077554c79/research/gilbreath-repeat-wheel-moving-circle-exponent.md) and the [atlas comparison of both wheel exponents](https://github.com/eliottcassidy2000/abstract-structures/blob/d4585255f459b51b17f31e4f3642b2339a76a4f2/research/gilbreath-periodic-wheel-two-quantifier-exponents.md). Neither orders the *actual least admissible odd multiplier Q* at every finite repeat length.

At baseline **7Q**, use the following two first-return words:
```
A (16 signs): ++++--------++++
B (24 signs): +++++-+----------+-+++++
```
The first comes from the reflection of the second carrier, with the base always at the left. The signed position and weighted debt both reset. The least odd multipliers, testing every possible offending prime and retaining both terminal sites, are:

| Total signs | A: least Q | B: least Q |
|---:|---:|---:|
| 48 | **9,555** | 18,445 |
| 96 | 493,991,355 | **255,255** |

For example, at 48 signs B has the smaller *mandatory* divisor (35 versus 195), and the smaller *universal* divisor (4,849,845 versus 100,280,245,065), yet the larger true minimum. At 96 signs its success is already at three times the mandatory product. The answer also depends on which integer baseline is held fixed: raising the baseline to 11Q reverses the 96-sign ranking, with minima 172,389,945 and 2,342,475,135 respectively.

For asymptotic context, at baseline 7Q the rigorous moving-circle brackets per sign are A: mandatory (0.16437,0.16482), universal (0.61382,0.61990); B: mandatory (0.13242,0.13332), universal (0.53559,0.55059). They use period translations 112Q and 144Q respectively in half-gap units. These brackets strictly favor B on both asymptotic proxy measures, but do not establish an asymptotic ordering of the actual least Q. They follow by inserting the coefficients generated below into the atlas grid enclosure (8192 phase steps and midpoint error T·range(v)/2 in grid units).

## Finite exact replay

Represent each prospective prime location in half-gap units, since multiplication by 2 preserves residue coverage at odd primes. One return of K signs plus its two terminal sites gives offsets a_i Q+b_i for i=0,…,K+1. Repeating r times translates by the constant-coefficient-free amount TQ. A bad phase for p is one whose offset set occupies all p residues. Primes above K·r+2 cannot be bad. Compare all odd multiples of the mandatory product in increasing order, not just the extremes of the circular gaps.
```js
const W=["++++--------++++","+++++-+----------+-+++++"].map(w=>[...w].map(z=>z==="+"?1:-1));
const mod=(a,p)=>(a%p+p)%p;
function least(w,k,N){
 let u=0,v=0,a=k,b=0,S=[];
 for(let j=0;j<=w.length+1;j++){
   S.push([u,v]);if(j===w.length+1)break;
   u+=a;v+=b;if(j<w.length){a+=(j%2)*w[j];b+=w[j];}
 }
 if(a!==k||b||S[w.length][1])throw Error("not a return");
 const T=S[w.length][0];
 const X=Array.from({length:N+2},(_,j)=>{
   const [x,y]=S[j%w.length];return [x+Math.floor(j/w.length)*T,y];
 });
 let M=1n,U=1n,optional=[];
 for(let p=3;p<=X.length;p+=2){
   let prime=true;for(let d=3;d*d<=p;d+=2)if(p%d===0){prime=false;break;}if(!prime)continue;
   const bad=new Set();
   for(let z=0;z<p;z++)if(new Set(X.map(([a,b])=>mod(a*z+b,p))).size===p)bad.add(z);
   if(bad.has(0))throw Error("carrier");
   if(bad.size)U*=BigInt(p);
   if(bad.size===p-1)M*=BigInt(p);else if(bad.size)optional.push([BigInt(p),bad]);
 }
 let t=1n;while(optional.some(([p,b])=>b.has(Number(M*t%p))))t+=2n;
 return [M*t,M,U].map(String).join(",");
}
const got=[least(W[0],7,48),least(W[1],7,48),least(W[0],7,96),least(W[1],7,96),
           least(W[0],11,96),least(W[1],11,96)];
if(got.join("|")!==[
 "9555,195,100280245065","18445,35,4849845",
 "493991355,838695,16294579238595022365","255255,85085,6541380665835015",
 "172389945,440895,1649022598760045145","2342475135,111546435,307444891294245705"
].join("|"))throw Error("wheel");
```

These are admissible physical gap tapes with positive constant next row, not established consecutive-prime occurrences.
