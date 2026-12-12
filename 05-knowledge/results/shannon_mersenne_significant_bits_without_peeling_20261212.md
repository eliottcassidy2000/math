
# Significant bits recover Mersenne-padded clock laws without peeling

[Raw moments of the padded read can be arbitrarily close despite unchanged total variation](https://github.com/eliottcassidy2000/math/commit/01cf3a27680fb8134a1433c05453eeadb9467438). The [fixed-point precision and peeling laws](https://github.com/eliottcassidy2000/math/commit/9e2cf697f380cb7242445cf59c5b0dd5a6906150) quantify the loss of rounding the reciprocal itself. A different, scale-invariant read nearly eliminates this loss, with **zero marked clocks, zero peels, and a bit budget independent of the padding range**.

Let d be the old divisor (in the union of the supports for two fixed odd parts M,N). Write D=d∏_(r active)(2^r−1) for the padded denominator. Take the first b fractional bits of its binary mantissa, dropping its whole exponent:

    R_b(D) = floor( 2^b ( D / 2^floor(log₂ D) − 1) ).

If Δ is the exact total variation of the old read, the total variation of the two R_b laws is

    Δ [1−O_(M,N)((log log b / log b)^2)],

uniformly in the upper padding limit Y as b→∞. More precisely this means it lies between Δ and (1−C_(M,N)(log log b/log b)²)Δ. This is a different measurement, not a decoding rule applied to a reciprocal already rounded to zero. It reads significant rather than absolute bits.

## Why the integer scale can be forgotten

Padding clocks are distinct primes r not dividing the old joint order. Their active indicators are independent Bernoulli(1/r), independent of the old divisor. Each contribution to log₂ D equals the integer r plus log₂(1−2^(-r)). Consequently all clocks above b together move the logarithmic phase by at most

    Σ_(r>b) |log₂(1−2^(-r))| ≤ 2·2^(−b)/log 2.

This bound is deterministic, even if all such clocks are active. The old divisor and the active clocks at most b produce an odd prefix integer D₀. Distinct pairs (old divisor, prefix subset) yield distinct odd integers: the Mersenne factors are pairwise coprime and coprime to all possible old divisors. Two distinct odd integers at most H have circular log₂ distance at least 1/(2 H log 2). To see this, multiply the smaller by the power of two that minimizes that log distance. The scaled integer is at most 2H and cannot equal the other odd integer, so their ordinary logarithms differ by at least 1/(2H).

Let D_max be the largest possible old divisor, and fix K=ceil(log₂ D_max)+5. On the good event that the total active prefix bit-length S=Σ_(r≤b) r·1_active is at most b−K, all possible prefix integers obey D₀≤D_max 2^(b−K). The separation of their phases exceeds twice the maximum tail drift plus the logarithmic diameter of a mantissa bin (at most 2^(−b)/log 2). Therefore each observed bin is consistent with at most one good old divisor, even if the reader doesn't know the prefix or the tail. One exact decoder is to enumerate the good prefix values and label the bins they can reach after the possible tail drift.

## Uniform relative error, with no factor of Y

Take y=b/(log b)^4. The expected bit-length contributed by primes at most y is at most π(y)=O(b/(log b)^5). Here the elementary Chebyshev bound π(x)=O(x/log x) suffices; it follows by bounding the product of primes in each dyadic interval with the central binomial coefficient. Hence by Markov their subtotal exceeds b/(log b)^2 with probability O((log b)^(-3)). The expected number of active primes in (y,b] is O(log log b/log b) by partial summation of the same prime bound. Independence gives probability O((log log b/log b)^2) that two or more are active. In the remaining case, an excessive S requires one active prime in (b−K−b/(log b)^2,b], of probability O_(K)((log b)^(-2)) even counting every integer in that interval. Removing forbidden padding primes or truncating earlier at Y only helps these upper bounds.

The good event depends only on the independent padding. Conditional on it, the observed total variation is exactly Δ because the old divisor is decoded. On the bad event the observed total variation is ≤Δ by data processing with the same padding law. Recombine the two signed measures and apply the reverse triangle inequality; loss is at most 2·Pr(bad)·Δ. This establishes the stated uniform relative bound, including when the original Δ is small.

## Exact comparison

For 105 versus 5607, padded by the independent prime clocks 5,7,13, the exact distance is 25/66. At b=8 the absolute reciprocal read retains distance 1048/5005, while the mantissa read already gives 436/1155. At b=12 the mantissa gives the full 25/66, while the fixed-point reciprocal read gives 300/1001. The following finite replay uses only rational arithmetic and leading binary digits; it is illustrative, not a claim of exact full recovery at b=12 for every larger pad.

```js

const gcd=(a,b)=>b?gcd(b,a%b):a;
const f=(a,b)=>{const d=gcd(a<0n?-a:a,b);return [a/d,b/d]};
const add=([a,b],[c,d])=>f(a*d+b*c,b*d);
const mul=([a,b],[c,d])=>f(a*c,b*d);
const sub=(a,[c,d])=>add(a,[-c,d]);
const abs=([a,b])=>[a<0n?-a:a,b];
function law(n){
 const M=new Map;let y=1n,h=0n;do{y=y*2n%n;h++;const r=gcd(n,y-1n);M.set(r,(M.get(r)||0n)+1n);}while(y!==1n);
 return [h,new Map([...M].map(([u,c])=>[u,f(c,h)]))];
}
function moment([_,p],s){let y=[0n,1n];for(const [r,u] of p)y=add(y,mul(u,[1n,r**BigInt(s)]));return y;}
const X=law(105n),Y=law(5607n), ps=new Set([...X[1].keys(),...Y[1].keys()]);let tv=[0n,1n];
for(const x of ps)tv=add(tv,abs(sub(X[1].get(x)||[0n,1n],Y[1].get(x)||[0n,1n])));
tv=mul(tv,[1n,2n]);
console.log({x:[String(X[0]),[...X[1]].map(a=>[String(a[0]),a[1].map(String)])],y:[String(Y[0]),[...Y[1]].map(a=>[String(a[0]),a[1].map(String)])],tv:tv.map(String),alpha:moment(X,1).map(String),second:[moment(X,2).map(String),moment(Y,2).map(String)]});
let W=1n;for(const p of [5,7,13])W*=((1n<<BigInt(p))-1n);
const Z=law(W),U=law(105n*W),V=law(5607n*W);
for(let s=1;s<=6;s++){
 const z=moment(Z,s),x=moment(X,s),y=moment(Y,s);
 if(String(moment(U,s))!==String(mul(z,x))||String(moment(V,s))!==String(mul(z,y)))throw Error("coupled clock");
}


function read(P,b,type){
 const [,M]=P,B=BigInt(b),scale=1n<<B,out=new Map;
 for(const [d,p] of M){
   const t=type==="linear"?scale/d:((d<<B)>>BigInt(d.toString(2).length-1))-scale;
   out.set(t,add(out.get(t)||[0n,1n],p));
 }
 return out;
}
function TV(a,b){
 let z=[0n,1n];for(const x of new Set([...a.keys(),...b.keys()]))z=add(z,abs(sub(a.get(x)||[0n,1n],b.get(x)||[0n,1n])));
 return mul(z,[1n,2n]);
}
for(const b of [4,8,12,16,20,24,40]){
 console.log({b,linear:TV(read(U,b,"linear"),read(V,b,"linear")).map(String),
 mantissa:TV(read(U,b,"mantissa"),read(V,b,"mantissa")).map(String)});
}

```
