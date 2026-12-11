# A sharp one-full-count plus short-residue decoder for the triangle tower

Let b be any binary word of length k and L≥1. Write H(w) for the ordinary Hamilton-path count in the marked-root triangle tower. Use the two tournaments b0^L and b10^(L−1), on the same 3(k+L)+1 vertices and differing in just the first guard's root arc. Keep the **full** count of the first and only the second count modulo 2^h. Put

    s=max(0,ceil((k−L−1)/2)),
    h=0 if s=0, and h=max(2,2s−1) otherwise.

This recovers every word, with no search, and h is exactly optimal for these two probes on arbitrary binary words. In particular, one guard triangle and one roughly k-bit residue replace the second full count. This complements the [all-one single-count encoding](https://github.com/eliottcassidy2000/math/commit/06878269a42a42d9a6fd98f101a133a54a197383); it claims neither optimality over other first guards nor anything about the Chan–Pak spectrum. It works on row-major Rule 30 without assuming anything about its dynamics. The padding is a probe, not a nested subsequence of Rule 30.

**Read the suffix.** For a word w write B(w) for its base-four address with digits 0/1, R(w)=Σ_(i<j)4^(j−i−1)w_i w_j, and A(w) for the number of adjacent 11 pairs. By the [boundary-run formula](https://github.com/eliottcassidy2000/math/commit/42d5487ac65a2c3ac5d758683cdccf31b69d74b8), N(w)=H(w)/3^(|w|−2)=9+9(B−R)−A−3 last(w). Write N₀,N₁ for the normalized counts of the two probes. Their difference is

    N₁−N₀ = 9·4^(L−1) − 3[L=1] − 9B(b) − last(b).

Changing that arc changes B by 4^(L−1), R by B(b), A by last(b), and the last bit only if L=1. Normalization of a residue costs nothing since 3 is odd. If s>0, the known quantity 9B(b)+last(b) modulo four is twice the last bit. Subtract the last bit and invert 9 modulo 2^h. The last s base-four digits are then exact because occupied bit positions are 0,2,…,2s−2.

**Read the prefix.** Split b=pt with suffix t of length s, and let C be the reverse base-four address of t. Cross terms in R(b) are B(p)C. With V=4^L and K=V4^s−C, subtract the suffix-only contribution from N₀ and divide by nine:

    D=(N₀−9)/9−V B(t)+R(t)+A(t)/9
      =K B(p)−R(p)−(A(p)+last(p)first(t))/9.

Use zero for the seam when t is empty. If m=k−s, the correction E=R(p)+(A(p)+seam)/9 satisfies 0≤E≤B(p)/3<4^m/9. Indeed R(p)≤(B(p)−weight(p))/3 and A(p)+seam≤weight(p). Also C≤(4^s−1)/3 and L≥1, so K≥(11/12)4^(L+s). Since L+2s≥k−1, K≥11·4^m/48>4^m/9. It follows that B(p)=ceil(D/K), with leading zeros restored from m. Thus neither prefix nor suffix requires a list search.

**Sharpness.** Suppose s>0, let q=s−1, and change one payload bit from 0 to 1 at offset q from the right. All bits are zero except for a common earlier 1 at distance L+q+1 from the changed bit. That earlier bit exists because 2q≤k−L−2, and is nonadjacent. The first probe's B−R contribution changes by 4^L·4^q−4^(L+q)=0; its adjacency term does not change. So both first counts coincide. The second raw counts differ by an odd factor times 9·4^q+[q=0]. Its 2-adic valuation is 1 if q=0 and 2q otherwise, exactly h−1 in both cases. Hence reducing the width by even one loses a pair. Leading-zero arbitrary words are allowed in this lower bound; no lower bound is asserted on Rule 30 alone.

**Replay.** 212,992 exact formula decodes, 66 explicit sharpness pairs and 44 literal subset-DP checks up to 13 vertices. The formula replay:

```js
function read(b) {
 let B=0n,R=0n,A=0n,z=0n;
 for(const d of b){const x=BigInt(d);R+=x*B;B=4n*B+x;A+=z*x;z=x;}
 return {B,R,A,z,N:9n+9n*(B-R)-A-3n*z};
}
function decode(k,L,N0,N1){
 const s=Math.max(0,Math.ceil((k-L-1)/2)), V=4n**BigInt(L);
 let t="",C=0n;
 if(s){
  const h=Math.max(2,2*s-1),M=2n**BigInt(h);
  const d=((9n*(V/4n)-3n*BigInt(L===1)+N0-N1)%M+M)%M;
  const last=(d%4n)/2n;
  // Only the low 2s-1 bits of B are needed. Invert the odd 9.
  let inv=1n; for(let j=1;j<h;j++)if((9n*inv-1n)&(1n<<BigInt(j)))inv+=1n<<BigInt(j);
  let S=(((d-last)*inv)%M+M)%M;
  for(let i=0;i<s;i++){const z=S%4n; if(z>1n)throw Error("address"); t=String(z)+t;C=4n*C+z;S/=4n;}
 }
 const {B,R,A}=read(t),K=V*4n**BigInt(s)-C;
 const D=N0-9n-9n*(V*B-R)+A;
 let P=(D+9n*K-1n)/(9n*K);
 let y="";for(let i=0;i<k-s;i++){const z=P%4n;if(z>1n)throw Error("prefix");y=String(z)+y;P/=4n;}
 if(P)throw Error("length");
 return y+t;
}
let tests=0,lower=0;
for(let k=1;k<=13;k++)for(let L=1;L<=k+1;L++){
 const s=Math.max(0,Math.ceil((k-L-1)/2)),g="0".repeat(L),f="1"+g.slice(1);
 for(let i=0;i<2**k;i++){const b=i.toString(2).padStart(k,"0"),N0=read(b+g).N,N1=read(b+f).N;
  if(decode(k,L,N0,N1)!==b)throw Error(JSON.stringify([k,L,b]));tests++;}
 if(s){
  const q=s-1,m=k-q-1,p=m-1-L-q;
  if(p<0||p>=m-1)throw Error("position");
  const a=Array(k).fill("0");a[p]="1";const b=a.join("");a[m]="1";const c=a.join("");
  const X=read(b+g).N,Y=read(c+g).N,U=read(b+f).N,W=read(c+f).N;
  const T=BigInt(Math.max(2,2*s-1));
  if(X!==Y||(U-W)%(1n<<(T-1n))||!((U-W)%(1n<<T)))throw Error("sharp");
  lower++;
 }
}
console.log({tests,lower});
```
