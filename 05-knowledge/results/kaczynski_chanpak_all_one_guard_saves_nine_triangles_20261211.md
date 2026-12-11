# One Hamilton count: an all-one guard saves nine triangles

The [sharp all-zero guard](https://github.com/eliottcassidy2000/math/commit/7a6b1ea443d5569a64f402b32fe56a770e32f406) needs k−1 triangles for arbitrary length-k binary words, k≥12. In the same triangle tower, a uniform all-one guard of length **k−10** is enough for every k≥12. The same certificate shows that length k−9 is enough for k≥10. This saves 27 vertices versus the zero guard in the first range. It is a statement about this one-count decoder, not Chan–Pak cofiniteness or an optimum among all guards.

For a payload b, let B be its base-four address (bits in {0,1}), R=Σ_(i<j)4^(j−i−1)b_ib_j, and a its number of adjacent 11 pairs. Applying the [boundary-run formula](https://github.com/eliottcassidy2000/math/commit/42d5487ac65a2c3ac5d758683cdccf31b69d74b8) to b1^L gives, after dropping guard-only constants,
 N/9 = K B − R − (a+b_k)/9,   K=(2·4^L+1)/3.
Indeed the cross-block contribution to R is B(4^L−1)/3, the full address multiplies B by 4^L, and the guard seam adds b_k to the adjacency count.

Let r=k−L−1. As 0≤R+(a+b_k)/9≤B/3, equality of counts implies |ΔB|<4^k/(9K)<(2/3)4^r. Distinct prefixes of length L+1 have addresses separated by at least (2·4^r+1)/3 even with the most favorable suffixes. Thus potential collisions have the very same prefix address P and final prefix bit e.

For the final r bits of each candidate, let B_s be its ordinary base-four address, C_s its reversed base-four address, R_s its internal quadratic sum, and A_s=e times the first suffix bit plus the internal adjacency count plus the last suffix bit. Order the suffixes so that B=ΔB_s>0. Put C=ΔC_s and R=ΔR_s+ΔA_s/9. Equality requires ΔA_s≡0 mod 9 (rather than requiring ΔA_s=0). Then
  P = [(2·4^L+1)B−3R]/(3C),
and this fraction must be nonnegative, integral, at most (4^(L+1)−1)/3, and have base-four digits 0/1 with last digit e. Distinct suffixes have C≠0.

The finite certificate below settles all L for r=8,9. For L<r+24 it checks the unique candidate P explicitly. For L≥r+24, the range bound forces C>0 and B≤2C: if B>2C it would require 2·4^L(B−2C)≤3R−B−C, impossible since |R|≤4^r. Now split 3C=2^v d with d odd. Since v<2r, the actual numerator's term 2B·4^L disappears modulo 2^v·4^24. Thus the first 24 base-four digits of P are exactly those of (B−3R)/(2^v d) in the 4-adic ring, provided the constant numerator is divisible by 2^v. These digits can be read one at a time by reducing the current numerator times d modulo 4, then subtracting digit times d and dividing by 4. The remaining candidates must also satisfy (2B·4^L+B−3R)≡0 mod d; enumerate the finite powers-of-four cycle in the odd modulus. This eliminates all remaining possibilities for unbounded L. All integer arithmetic in the cycle uses products below 2^53; P and digit computations use BigInt.

Exact certificate outputs: r=8 gives 2097 large-range candidates (60 reach the odd-modulus cycle), none survive and there are no small-L collisions. For r=9 the corresponding counts are 8811 and 97, with no unbounded survivors and only L=1 failing. That failure has prefix address 4 (prefix 10) and suffixes 011001110 versus 111010001; it matters at k=11, not for the claimed k≥12. To decode, subtract the guard-only constant and divide by K to get Y. Since the omitted correction is nonnegative and bounded above by 4^k/9, the address lies in [Y,Y+4^k/(9K)]. This interval is shorter than 4^r. Dividing by 4^r, the floor can therefore give at most two consecutive possible prefix addresses. Reject those with forbidden digits and test the 2^r suffixes for each remaining prefix, using the exact count. Thus the suffix work is bounded independently of the payload length.

~~~js
function tails(r,e){
 return Array.from({length:2**r},(_,n)=>{
  const a=Array.from({length:r},(_,i)=>(n>>(r-1-i))&1);
  let B=0n,C=0n,R=0n,A=e*a[0]+a[r-1];
  for(let j=0;j<r;j++){B=4n*B+BigInt(a[j]);C+=BigInt(a[j])*4n**BigInt(j);
    if(j)A+=a[j-1]*a[j];for(let i=0;i<j;i++)R+=BigInt(a[i]*a[j])*4n**BigInt(j-i-1);}
  return [B,C,R,A,a.join("")];
 });
}
function good(P,e,V){
 if(P<0n||P>(4n*V-1n)/3n||Number(P%4n)!==e)return false;
 for(;P;P/=4n)if(P%4n>1n)return false;return true;
}
function certify(r){
 const cutoff=r+24,bad=new Map();let largeChecks=0,cycles=0,survivors=0;
 const Vs=Array.from({length:cutoff},(_,l)=>4n**BigInt(l));
 for(let e=0;e<2;e++){
  const a=tails(r,e);
  for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++){
   const x=a[i],y=a[j],dA=y[3]-x[3]; if(dA%9)continue;
   const B=y[0]-x[0],C=y[1]-x[1],R=y[2]-x[2]+BigInt(dA/9),D=3n*C,Z=B-3n*R;
   for(let l=1;l<cutoff;l++){const V=Vs[l],N=2n*B*V+Z;
    if(!bad.has(l)&&N%D===0n&&good(N/D,e,V))bad.set(l,[x[4],y[4],String(N/D),e]);}
   if(C<0n||2n*C<B)continue;largeChecks++;
   let odd=D,Q=Z,ok=true;
   while(odd%2n===0n){if(Q%2n){ok=false;break;}odd/=2n;Q/=2n;}
   if(!ok)continue;
   for(let k=0;k<24;k++){const b=((Q*odd)%4n+4n)%4n;
    if(b>1n||(k===0&&Number(b)!==e)){ok=false;break;}Q=(Q-b*odd)/4n;}
   if(!ok)continue;cycles++;
   const m=Number(odd), bb=Number((2n*B)%odd),zz=Number(Z%odd);
   let w=4%m,seen=new Set();
   while(!seen.has(w)){if((bb*w+zz)%m===0){survivors++;break;}seen.add(w);w=4*w%m;}
  }
 }
 return {r,largeChecks,cycles,survivors,bad:[...bad.entries()].sort((a,b)=>a[0]-b[0])};
}

const a=certify(8),b=certify(9);
if(a.largeChecks!==2097||a.cycles!==60||a.survivors||a.bad.length||
   b.largeChecks!==8811||b.cycles!==97||b.survivors||
   JSON.stringify(b.bad)!==JSON.stringify([[1,["011001110","111010001","4",0]]]))
 throw Error("guard certificate");
~~~
