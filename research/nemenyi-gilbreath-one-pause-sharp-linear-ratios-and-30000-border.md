# Sharp linear border ratios and a 30,000-offset fence for one-pause periodic Gilbreath controls

22 December 2026. Extends Kaczynski's [Newton-resultant 2d+19 border](https://github.com/eliottcassidy2000/math/blob/a19cd1e4550c05de27bda7163f1a006d27c8a4bb/research/kaczynski-gilbreath-one-pause-border-newton-resultants.md) and Shannon's [conic Fourier intermediate-prime veto](https://github.com/eliottcassidy2000/math/blob/1e0f37ba3dce9867589c121fd311315221db1201/research/shannon-gilbreath-long-run-conic-fourier-intermediate-prime-veto.md). The new exact finite compiler works directly on the two square-image banks, so every interval length is checked simultaneously. This remains a periodic independent-start model, not a theorem on consecutive primes.

## 1. Monotone square-image threshold

For even d and odd prime p>d put M=d−1, h=d/2. The one-pause conic is K=j²+M r² (absorb the square d²), with |j|<=h. Let Q be all squares in F_p including0 and N its nonsquare complement with zero adjoined. For each sign σ define
    C_σ(h) = union_(j=0)^h (j² + Q_σ),
where Q_+=Q, Q_−=N. It is monotone in h. Define h_σ(p) as the least h with C_σ(h)=F_p. Then the exact safety criterion (some omitted K) is h<h_{χ(M)}(p). This is the maximum, over target values K, of the minimum centered first-coordinate absolute value of a conic representation (second coordinate unrestricted). It differs from an integer square-sum graph or a bare count of quadratic residues.

Using a p-bit mask B for Q_σ, the update simply unions a cyclic rotation of B by j² mod p. Hence one computes both thresholds once for each p, and thereby the ENTIRE d census, rather than running separate conic searches for each (d,p) or factoring a resultant for each offset.

For all 4,201 primes 5<=p<40,000, exact integer bitsets give global maximum h_σ(p)=28, unique at p=22,273 and σ=− (its other threshold is15). The largest safe d in this bank is 52. For each even d below54 the least safe prime in the bank is:
```
d: 4  6  8 10 12  14  16  18  20  22  24  26  28  30
p:13 19 29 41 97 157 167 167 293 557 547 661 937 2083
d:  32   34   36   38   40    42    44    46    48    50    52
p:2083 2083 2083 5441 5653 19531 12497 12497 33637 33637 22273
```
For d>=54 none in the bank. The table gives true least safe primes wherever listed because any untested prime exceeds 40,000.

## 2. Exact sharp global linear borders

Let R(D)=inf p/d over even d>=D and safe prime p>d. For D=4,6,8,10,12,14,16,18, the exact sharp values are
```
D       4     6     8      10      12      14       16       18
R(D)   19/6  19/6  29/8   41/10   97/12   167/18   167/18   167/18
```
The infima are attained by the indicated pairs, with explicit omitted K=3 for (d,p)=(6,19), 19 for (8,29), 28 for (10,41), 46 for (12,97), and 97 for (18,167).

Proof outside the finite scan: Shannon's complete conic Fourier criterion (from [Weil](https://doi.org/10.1073/pnas.34.5.204)) makes every nonzero K represented whenever
    (d+1)(1−1/p) > 2 sqrt(p) H_((p−1)/2).
The zero K is always covered by j=r=0. For p>=40,000, H_m<=log m+0.7 for m>=5, because H_5−log5<0.7 and H_m−log m decreases. If p/d<=167/18 then (d+1)(1−1/p)>p/(167/18); at p=40,000,
    sqrt(p)=200 > 2*(167/18)*(log(20,000)+0.7)
and the ratio sqrt(p)/(log(p/2)+0.7) increases thereafter. Therefore no prime beyond the exact bank can improve any listed ratio. The finite bank proves all remaining strict exclusions; its listed omitted targets prove sharpness.

In fact the same analytic bound holds for ratio 47/5=9.4 at p>=40,000, since 2*(47/5)*(log(20,000)+0.7)<200. The finite scan has no safe p/d<=47/5 at d>=20. Hence every even d>=20 and every prime d<p<=(47/5)d is unsafe; no claim that 47/5 is optimal.

**New additive border:** For every even d>=54 and every prime d<p<=2d+30,000, the one-pause conic covers all targets. For p<40,000 the exact threshold scan excludes all d>=54. For p>=40,000, the additive condition gives d>=(p−30,000)/2>=p/8, hence p<=8d and the global linear theorem applies. This directly extends the 2d+19 fence in the large-d regime. For the remaining small d the least-safe table above is the exact result, rather than a hidden exception convention.

## 3. Exact executable replay

No prime factorization, moment approximation, or floating point modular arithmetic is used.
```js
const P=40000,isp=new Uint8Array(P).fill(1);isp[0]=isp[1]=0;
for(let p=2;p*p<P;p++)if(isp[p])for(let j=p*p;j<P;j+=p)isp[j]=0;
let min={},maxD=0,maxH=0,count=0,violations=[];
const limits=[[4,19,6],[6,19,6],[8,29,8],[10,41,10],[12,97,12],[14,167,18],[16,167,18],[18,167,18],[20,47,5]];
for(let p=5;p<P;p+=2)if(isp[p]){
 count++;let sq=new Uint8Array(p),v=0;
 for(let x=0;x<=(p-1)/2;x++){sq[v]=1;v+=2*x+1;if(v>=p)v-=p}
 let hex=Array(Math.ceil(p/4));for(let i=0;i<hex.length;i++)hex[hex.length-1-i]=((sq[4*i]||0)+2*(sq[4*i+1]||0)+4*(sq[4*i+2]||0)+8*(sq[4*i+3]||0)).toString(16);
 let Q=BigInt("0x"+hex.join("")),Pbit=BigInt(p),mask=(1n<<Pbit)-1n,N=(mask^Q)|1n;
 function thresh(B){let U=B,h=0;while(U!==mask){h++;let j=BigInt(h*h%p);U|=((B<<j)&mask)|(B>>(Pbit-j))}return h}
 let hp=thresh(Q),hm=thresh(N);maxH=Math.max(maxH,hp,hm);
 for(let h=2;h<Math.max(hp,hm)&&2*h<p;h++)if(h<(sq[2*h-1]?hp:hm)){
  let d=2*h;maxD=Math.max(maxD,d);if(min[d]===undefined)min[d]=p;
  for(let [D,num,den]of limits)if(d>=D&&(den*p<num*d||(D===20&&den*p===num*d)))violations.push([D,d,p]);
 }
}
if(count!==4201||maxH!==28||maxD!==52||violations.length)throw Error("census");
console.log({count,maxH,maxD,min,violations});
```
The zero-based square recurrence (x+1)²=x²+2x+1 computes Q exactly; modular rotation uses BigInt bitwise operations. The data were independently computed up through8192 with explicit x² mod p and direct conic enumeration for the sharp witnesses. The 40,000 scan is fully completed. No larger scan is claimed.

## Archive bridges
- [September THM-4505 square-sum and zigzag thresholds](https://github.com/eliottcassidy2000/math/commit/cdd1d59640afc802a0ba9ae0ab3351b04564ea4f): the first usable square-sum chain is an exact threshold in a growing prefix. The present modular threshold similarly measures the first full neighborhood cover, but on the conic residue carrier rather than the integer Hamilton path.
- [Exact selective prime obstructions 8/13/20 and cousin-prime image](https://github.com/eliottcassidy2000/math/commit/aa43f3ad6b88970d74d91350c8ed33229d53c88b): the first failing named prime is stronger than a generic density statement. Here we preserve the first SAFE prime for each physical d, not merely the number of omitted residues.
- [Opposed quadratic image cold-delay slope](https://github.com/eliottcassidy2000/math/commit/02c902f3f94fd06c05511908d89b51217b389d9d): its two literal quadratic images distinguish sign from cardinality. Here the two masks Q,N similarly retain the actual image, permitting the exact minimum cover read.

This does not settle arbitrary periodic controls or actual prime adjacency.
