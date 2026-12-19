# Rule 180 twisted returns without iterating over marker necklaces

The [twisted return theorem](https://github.com/eliottcassidy2000/math/blob/bf30160139261348312aca88521f44ee46f08142/research/rule180-twisted-ring-returns-pascal-necklaces.md) counts the solutions of T^t x=S^s x in moving coordinates. Its anchored part was written as a sum over cyclic marker words. Here is a sparse rational coefficient formula and an O(g)-arithmetic-operation recurrence for that part, with g=gcd(p,s). It computes the weighted count directly without listing necklaces, and preserves named sites instead of identifying rotations.

## Root a cyclic marker at a fixed-zero sentinel

In the marker orientation, every nonalternating marker with no adjacent ones has a unique cyclic parsing into monomers 0 and dimers 10. Each dimer has one free bit, hence weight 2. An alternating marker has no monomer and is handled by the separate polynomial gcd term. Between successive monomers there is one Pascal chain, of length equal to the number of dimers between those monomers. Set B=2^v₂(t p/g). The return condition for an anchored chain is length <B.

A monomer followed by j dimers has weight 2^j and length 1+2j, for 0≤j<B. Define its generating polynomial P(z)=z Σ_(j=0)^(B−1)(2z²)^j. In a configuration with k monomers, mark any of those k and use it to read an ordered list of k blocks, starting at one of g physical positions. Each configuration is counted k times, not once per distinct rotation of its list. Its total is therefore

    C(g,B) = g [z^g] Σ_(k≥1) P(z)^k/k = [z^g] z P'(z)/(1−P(z)).

This factor counts the periodic markers with their correct labeled multiplicity even when the block list repeats. For example, when B=1 it gives only the all-zero marker, as it should.

## Sparse linear pass

Put k=2B+1, E=2^B, and F=1−z−2z²+E z^k. Since 1−P=F/(1−2z²), the rational series is

    z P'(z)/(1−P(z)) = (z+4z²−k E z^k)/F − 4z²/(1−2z²).

The first rational term has just three recurrence taps, at lags 1, 2 and k, and three inhomogeneous terms. Compute up to g then subtract the closed second term, which is zero for odd g and 2^(g/2+1) for even g. If k>g, omit the large coefficient E entirely. In this range the count is explicitly 2^g+(-1)^g, minus 2^(g/2+1) when g is even. The whole twisted return count is 1+C(g,B), plus the alternating correction 2(2^D−1) when p,s are even. Here D=deg gcd((1+X)^t−X^(-s/2 mod p/2), X^(p/2)−1) over F₂, as in the twisted theorem. This note compresses the integer marker sum, not the separate gcd calculation. It can be used with divisor inversion for the exact stationary orbit census using s=−t.

The hidden object is a cyclic list of marked Pascal fibers. The anchor factor is the same distinction between a physical label and its orbit that matters in [the tournament clock archive](https://github.com/eliottcassidy2000/math/commit/d9fff6d1a16b69b6c983e5716bfcf0535ea8f1d8). Pascal differences themselves carry neither the marker labels nor the cyclic seam. Nothing here estimates the fixed Rule 30 center or prime-gap frequencies.

## Replay

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const mod=(a,b)=>(a%b+b)%b;
function compressed(g,B){
 const m=2*B+1, c=m<=g?1n<<BigInt(B):0n;
 const v=Array(g+1).fill(0n);
 for(let n=1;n<=g;n++){
  v[n]=v[n-1]+(n>=2?2n*v[n-2]:0n)
    +(n===1?1n:n===2?4n:0n);
  if(n>=m)v[n]-=c*(v[n-m]+(n===m?BigInt(m):0n));
 }
 return v[g]-(g%2===0?(2n<<BigInt(g/2)):0n);
}
function mul(a,b){let ans=0n;for(;b;b>>=1n,a<<=1n)if(b&1n)ans^=a;return ans;}
function pow(a,b){let ans=1n;for(;b;b=Math.floor(b/2),a=mul(a,a))if(b%2)ans=mul(ans,a);return ans;}
const deg=a=>a.toString(2).length-1;
function rem(a,b){while(a&&deg(a)>=deg(b))a^=b<<BigInt(deg(a)-deg(b));return a;}
function pgcd(a,b){while(b)[a,b]=[b,rem(a,b)];return a;}
function count(p,t,s){
 const g=gcd(p,mod(s,p)), c=p/g;
 let B=1,q=BigInt(c)*BigInt(t);while(q%2n===0n){B*=2;q/=2n;}
 let ans=1n+compressed(g,B);
 if(p%2===0&&s%2===0){
   const m=p/2,h=mod(-s/2,m);
   const D=deg(pgcd((1n<<BigInt(m))^1n,pow(3n,t)^(1n<<BigInt(h))));
   ans+=2n*((1n<<BigInt(D))-1n);
 }
 return ans;
}
let checks=0;
for(let p=1;p<=12;p++){
 const cap=(1<<p)-1, left=x=>((x<<1)|(x>>(p-1)))&cap;
 const shift=(x,s)=>((x>>s)|(x<<(p-s)))&cap;
 const T=x=>x^(left(x)&~left(left(x)));
 const seen=Array.from({length:13},()=>Array(p).fill(0));
 for(let x=0;x<=cap;x++){let y=x;for(let t=1;t<=12;t++){y=T(y);
  for(let s=0;s<p;s++)if(y===shift(x,s))seen[t][s]++;
 }}
 for(let t=1;t<=12;t++)for(let s=0;s<p;s++){
  if(count(p,t,s)!==BigInt(seen[t][s]))throw Error([p,t,s]);
  checks++;
 }
}
console.log(checks); // 936
```
