# Both sharp length-71 double-chord joins lift to the depth-64 corridor

[Ramanujan's two length-71 join cylinders](https://github.com/eliottcassidy2000/math/blob/4061f001fdf255b38b2eb9caf02b41e5b582ca74/research/ramanujan-collatz-first-double-square-shared-fresh-joins-at-71.md) each meet the **marked depth-64 no-111, nondescending corridor** on the same positive integral 5/13 Pell ray. The ordinary rivals need not be squares. Combined with the exclusion through 70 in the larger branch model, 71 is sharp even with the depth-64 requirement.

| Ternary branch parameter v mod 3^28 | Inverse lengths at 5,13 | Actual seed mod 2^64 |
|---:|:---:|---:|
| 693064755647 | 71,65 | 4465742917747235835 |
| 7208444259323 | 71,70 | 7912769150522121211 |

Let \(X+Y\sqrt D=\beta U^k\) on the established norm −2281206375 ray. The seed is \(x=(32(X/27875)^2-85)/113\); the other square root is \(Y/80\). Start from the published exponent and use the **odd part** of the existing global period times \(3^{28}\) as a search stride. This fixes the odd marks without fixing the dyadic one. The two displayed corrections work after lifting one binary digit at a time. A period of \(2^{67}\) in the correction parameter preserves the full modular point used by this replay, giving infinite families; it need not be minimal for preserving only the seed.

The replay certifies both chords and the entire 64-bit address from the *same* integral Pell point. The norm identity gives the second chord exactly by eliminating the seed. The inverse endpoints are positive and smaller at the least nonnegative branch representative, and their slopes in the branch parameter are strictly between zero and the seed slope. Thus they are positive and smaller throughout the positive part. Each forward multiplicative slope on the 64-letter word is at least one, and the affine carry is nonnegative. This is a finite-corridor existence proof, not general Collatz descent.

The two previously found length-54 square-source words share 35 and 37 initial inverse moves, respectively, with *both* length-71 words entering landing 5. Their first differences are at moves 36 and 38, not at the incoming edge. The square-source obstruction is not an obstruction to a long ordinary shared prefix.

```js
const rows=[
  {
    "t": "3732578240698944",
    "e": "325753111575629301527364418560203925",
    "step": "5337383254243667765232576328125",
    "period": "144115188075855872",
    "x": "4465742917747235835",
    "w": "1101101101011011011011011010101101101101101011011011010101101101",
    "r": "693064755647",
    "w5": "00000010010110010100010111101111111110011001101111111011110101111111111",
    "w13": "00001000111101001001101111010000111110101010111111111111101111111"
  },
  {
    "t": "655635751377472",
    "e": "90792030722886678295037952000203925",
    "step": "5337383254243667765232576328125",
    "period": "144115188075855872",
    "x": "7912769150522121211",
    "w": "1101101101011011011011011011011010101011011011010110110101101101",
    "r": "7208444259323",
    "w5": "00000010010110010100010111101111111110011001101111111011111101101111111",
    "w13": "0000100011110100100110111101000011111010101011111111111110111110101111"
  }
];
const D=125995n,N=2281206375n,V=[18008697289626458961461397250n,50734763773610780517650785n];
const mod=(a,m)=>(a%m+m)%m;
function unit(){let R=354n,P=0n,Q=1n,x=1n,z=0n,y=0n,w=1n;for(;;){let s=(P+R)/Q;[x,z]=[s*x+z,x];[y,w]=[s*y+w,y];if(x*x-D*y*y===1n)return[x,y];P=s*Q-P;Q=(D-P*P)/Q;}}
const U=unit();
function mul([a,b],[c,d],m){return [mod(a*c+D*b*d,m),mod(a*d+b*c,m)]}
function pow(k,m){let r=[1n,0n],u=U;for(;k;k>>=1n,u=mul(u,u,m))if(k&1n)r=mul(r,u,m);return r;}
if(V[0]**2n-D*V[1]**2n!==-N||U[0]**2n-D*U[1]**2n!==1n)throw Error("norm");
const x0=1019n+512n*3n**14n*12n,S=8192n*3n**14n,W=S*3n**28n,B=2n**64n*3n**42n;
const M=27875n**2n*80n*113n*B;
for(const o of rows){
 const E=BigInt(o.e)+BigInt(o.step)*BigInt(o.t),P=BigInt(o.step)*BigInt(o.period)*1024n;
 if(pow(P,M).join()!=="1,0")throw Error("period");
 const [X,Y]=mul(V,pow(E,M),M);
 if(X%27875n||Y%80n)throw Error("integral chord roots");
 const num=32n*(X/27875n)**2n-85n;
 if(num%113n)throw Error("integral seed");
 const x=mod(num/113n,B);
 if(String(x%2n**64n)!==o.x||mod(x-x0-S*BigInt(o.r),W))throw Error("joint mark");
 let t=x%2n**64n,s="",a=1n,d=1n;
 for(let i=0;i<64;i++){if(t&1n){s+="1";t=(3n*t+1n)/2n;a*=3n;}else{s+="0";t/=2n;}d*=2n;if(a<d||s.endsWith("111"))throw Error("height corridor");}
 if(s!==o.w)throw Error("parity word");
 const seed=x0+S*BigInt(o.r);
 if(V[0]<=0n||V[1]<=0n||U[0]<=1n||U[1]<=0n||E<=0n||(32n*(V[0]/27875n)**2n-85n)/113n<=seed)throw Error("height");
 let y=seed,b=W;const land={};
 for(let i=1;i<=13;i++){
  const odd=!!(y&1n);if(b&1n)throw Error("forward slope");
  if(odd){y=(3n*y+1n)/2n;b=3n*b/2n;}else{y/=2n;b/=2n;}
  land[i]=[y,b,odd];
 }
 for(const [i,word] of [[5,o.w5],[13,o.w13]]){
  let [z,m,odd]=land[i];if(!odd||word[0]!=="0")throw Error("fresh");
  for(const ch of word){if(ch==="0"){z*=2n;m*=2n;}else{if(z%3n!==2n||m%3n)throw Error("illegal odd inverse");z=(2n*z-1n)/3n;m=2n*m/3n;}}
  if(z<=0n||z>=seed||m<=0n||m>=W)throw Error("smaller");
 }
}
```
