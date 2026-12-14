# The inner order-eight band without an odd-prime sieve

The [order-eight Smith calculation](https://github.com/eliottcassidy2000/math/blob/20761b8c69d24b55542759eee76adffbfe5f7f4b/research/gilbreath_pascal_inner_order_eight_band_all_scale_exclusion_20261214.md) reduces the early band to

    R²=5·4^n+144·2^n+c,     1621≤c≤1733, n≥13.

That work already excludes the band by an odd-prime prefilter and Pell lift. Here is a simpler arithmetic closure: **a single valuation-sensitive 2-adic algorithm handles all 113 constants directly**. It admits 26 exponent classes at 72 bits, but only one representative compatible with the real size bound. That representative gives q=0 and is extraneous.

## The real cap uniformly over the band

Put X=5·2^n+72 and K=5c−5184>0. Normalize X+R√5 into [√K,U√K) with U=9+4√5, so the integer seed (x,y) has 0≤x<9√K, y>0, x²−5y²=−K, and 9x−20y<0. The last test says that one more inverse unit move makes the first coordinate negative, so it checks the upper boundary exactly. Here x=0 is impossible since K≡1 mod5. Thus there are 146 seeds over the 113 constants, by direct finite enumeration. Write α=x+y√5, β=x−y√5. Then α<1080 and −60<β<0. Also X_k≥8^k, hence n>3k−6, and k<n for n≥72.

The same real bound as in the prior paper now works without first sieving c. Apply [Matveev in the real formulation of Bugeaud–Mignotte–Siksek, Theorem 9.4](https://arxiv.org/pdf/math/0403046#page=16) to α/10,U,2 with exponents 1,k,−n. Indeed
`0< (α/10) U^k 2^(−n)−1=(144−βU^(−k))/(10·2^n)<32·2^(−n)`.
Using 100T²−20xT−K and the size bounds on α,β shows 2h(α/10)<log(100·108·6)<12. The other modified heights are bounded by 3 and 2. The real Matveev constant is <10^15, so n<10^18 as before. Exponents below 72 are checked directly.

## Valuation-sensitive lift

Let A=[[9,20],[4,9]], so A^(2^t)=[[u_t,5v_t],[v_t,u_t]]. Squaring gives v_(t+1)=2u_t v_t and u_(t+1)−1=10v_t², with u_t odd. Thus v₂(v_t)=t+2 and v₂(u_t−1)=2t+3, starting at t=0.

For n≥72, X≡72 mod2^72 and R²≡c mod2^72. Reject odd v₂(c); otherwise put e=v₂(c)/2, so any surviving R has valuation e. Start with every k modulo 2^e for each seed. On such a class v₂(R) is already determined: a shift by 2^e fixes the second coordinate modulo 2^(e+2). Reject unless that valuation is e and X≡72 mod 2^(2e+2). For t≥e, changing k by 2^t changes X by
`(u_t−1)X + 5v_t R`.
The first summand is divisible by 2^(2t+3), whereas the second has valuation t+e+2, strictly smaller. Thus the change flips exactly the next required bit of X and preserves all lower bits. Each retained class consequently has **one** lift per bit, until X is pinned modulo 2^72. The resulting exponent classes have modulus 2^(72−e−2), so testing their least nonnegative representatives suffices under the real cap (here all these moduli exceed 10^18).

Out of 146 seeds there are 26 surviving residue classes across ten constants. Only (c,x,y,k)=(1681,72,41,0) satisfies 3k−6<10^18; it has X=72 and hence q=0. No power 2^n qualifies. This proves the already stated arithmetic exclusion by another route, with no dependence on the 25-prime filter, and suggests the same workflow for other bands with c≠0.

## Replay

```js
const B=72,M=1n<<72n,A=[];let z=[9n,20n,4n,9n];
for(let t=0;t<B;t++){
 A.push(z);const [a,b,c,d]=z;
 z=[(a*a+b*c)%M,(a*b+b*d)%M,(c*a+d*c)%M,(c*b+d*d)%M];
}
const val=x=>{x=x<0n?-x:x;if(!x)return Infinity;let e=0;for(;!(x&1n);x>>=1n)e++;return e;};
const apply=([a,b,c,d],x,y)=>[(a*x+b*y)%M,(c*x+d*y)%M];
function isqrt(v){
 let x=1n<<BigInt((v.toString(2).length+1)>>1);
 while(true){const y=(x+v/x)>>1n;if(y>=x)return x;x=y;}
}
let all=[],cSurv=0,seedN=0,branches=0;
for(let c=1621;c<=1733;c++){
 for(let n=13;n<B;n++){
  const q=1n<<BigInt(n),r=5n*q*q+144n*q+BigInt(c),s=isqrt(r);
  if(s*s===r)throw Error("small n");
 }
 const K=5*c-72**2,seeds=[];
 for(let x=0;x*x<81*K;x++){
  const v=BigInt(x*x+K),y=isqrt(v/5n);
  if(5n*y*y===v&&9n*BigInt(x)<20n*y)seeds.push([BigInt(x),y]);
 }
 const cval=val(BigInt(c)),e=cval/2;
 let hits=0;seedN+=seeds.length;
 if(cval%2===0)for(const [a,b] of seeds)for(let k0=0;k0<2**e;k0++){
  let x=a,y=b,k=BigInt(k0);
  for(let i=0;i<e;i++)if((k>>BigInt(i))&1n)[x,y]=apply(A[i],x,y);
  if(val(y)!==e||val(x-72n)<2*e+2)continue;
  for(let t=e;t<B-e-2;t++){
   const bit=1n<<BigInt(t+e+2);
   if((x-72n)&bit){[x,y]=apply(A[t],x,y);k+=1n<<BigInt(t);}
   if(val(x-72n)<t+e+3)throw Error("lift");
  }
  hits++;
  if((1n<<BigInt(B-e-2))<=10n**18n)throw Error("orbit period");
  if(3n*k-6n<10n**18n)all.push([c,String(a),String(b),String(k)]);
 }
 if(hits)cSurv++;branches+=hits;
}
if(seedN!==146||branches!==26||cSurv!==10||JSON.stringify(all)!=='[[1681,"72","41","0"]]')throw Error("census");
console.log({seedN,branches,cSurv,all});
```

No claim is made about other order-eight bands, prime sign bits, or the integer wall.
