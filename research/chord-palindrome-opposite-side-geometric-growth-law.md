# The opposite chord-gap side grows for a geometric number of steps

**PROVED in fixed-dimensional distribution for the balanced palindrome code.** Sample a pivot with weight g^q for fixed q>1, and direct the marked shadow to the side of shrinking gaps. On the opposite side, let R_j be the j-th neighboring gap divided by the pivot gap, with absent neighbors set to zero. Then jointly for any fixed list of distances,
```
R_j  ==>  2^j · 1[J≥j],
P(J≥j) = 2^(−qj),       j≥1.
```
In particular, under squared-gap weighting the chance of two consecutive doublings tends to 1/16. The ladder of decreasing gaps can have length proportional to m; the number of opposite-side doublings stays tight. The two sides have distinct behaviors even after taking out the central gap size.

Use the [complementary large-gap charging proof](https://github.com/eliottcassidy2000/math/blob/5782aab468c97d31b8ef9bad72e5725c8c1d6d00/research/chord-palindrome-fixed-lag-correlation-dyadic-law.md), independently the [fixed-lag correlation proof](https://github.com/eliottcassidy2000/math/blob/81a2784dd844a743189f1b4a2b2aa8dd7f639205/research/littlewood-chord-palindrome-all-fixed-lag-correlations.md), and [Cauchy's tilted carry prefactor](https://github.com/eliottcassidy2000/math/blob/bf5a25aae6c1d7d855510e7afea97f4a33d4706c/research/cauchy-chord-palindrome-supercritical-moment-exact-prefactor.md). The new result is the complementary growth distribution rather than the correlation.

Put x=2^q and ρ=1−1/x. On the long-zero side the fixed short parameter a≥1 has limiting weights ρ^a/(x−1), so a=1 has probability 1/x. Conditional on that growth criterion, each further growth step needs the next trailing bit of the unchanged prefix to be zero. Indeed the opposite successor writes P=Q0 1^t and changes the type to (t+1,b+1), so the successor can grow again precisely when t=0. For j steps the requirement is a=1 and j−1 trailing zeros. Under the tilt the leading fraction weights the leading prefix digits by its q-th power, while any fixed suffix digits remain asymptotically independent Bernoulli bits with zero probability 1/x. This follows by approximating the fraction by its first L bits, applying finite-coordinate sampling without replacement at the two ends of a growing prefix, and letting L grow. Thus the growth event has limiting probability x^(−j). On the long-one side the short parameter b≥0 has limiting weights ρ^b/x; growth requires b=0 and successive trailing ones. Those ones have the same probability 1/x. Hence the result does not depend on the proportions of the two carry directions.

Each successful transition doubles the gap asymptotically by the affine carry formula. After the first failed transition, any fixed number of additional neighboring gaps stay in a bounded suffix block, as shown in the complementary-side proof. Their ratio to the macroscopic gap tends to zero in probability. The growth events for different j are nested, yielding the joint law. This controls fixed-distance ratios in distribution, not rare unbounded ratios or a moment interchange.

For an exact finite check at q=2, each admissible type contributes the sum of (Kz+C+2d)^2 over fixed-weight stripped prefixes. Restrict the tail event to a=1 with j−1 trailing zeros on the long-zero side or b=0 with j−1 trailing ones on the long-one side. The first two raw prefix moments follow by y→2y+d. At m=80 the exact weighted event ratios for j=1,2,3,4 truncate to 0.249999999434, 0.062499999858, 0.015624999964, 0.003906249990; their limits are 1/4, 1/16, 1/64, 1/256.

```js

const B=Array.from({length:181},(_,n)=>Array(n+1).fill(0n));
for(let n=0;n<B.length;n++)for(let k=0;k<=n;k++)B[n][k]=k===0||k===n?1n:B[n-1][k-1]+B[n-1][k];
const choose=(n,k)=>k<0||k>n?0n:B[n][k];
function unrank(n,k,j){let s="";for(;n>0;n--){const a=choose(n-1,k);if(j<a)s+="0";else{s+="1";j-=a;k--}}return s;}
function rank(n,k,U){
 if(U<0n)return 0n;
 if(U>=(1n<<BigInt(n))-1n)return choose(n,k);
 let ans=0n;
 for(let i=n-1;i>=0;i--)if((U>>BigInt(i))&1n){ans+=choose(i,k);k--;}
 return ans+BigInt(k===0);
}
function H(s){let a=0n,h=0n,p=0n;for(const x of s+[...s].reverse().join("")){const b=BigInt(x);if(!b)h+=a+p;a=2n*a+b;p=b;}return h;}

const mem=new Map();
function moments(n,w){if(w<0||w>n)return [0n,0n,0n];if(n===0)return [1n,0n,0n];const k=n+":"+w;if(mem.has(k))return mem.get(k);const [a,b,c]=moments(n-1,w),[d,e,f]=moments(n-1,w-1);const out=[a+d,2n*(b+e)+d,4n*(c+e+f)+d];mem.set(k,out);return out;}
function tail(m,h){let U=0n,V=0n;
 for(let a=1;a<m;a++)for(let b=0;b<m;b++){
  const n=2*m-a-b-2,w=m-a-1;
  if(choose(n,w)===0n)continue;
  const P="0"+"1".repeat(a)+"0".repeat(b),Q="1"+"0".repeat(b+1)+"1".repeat(a-1);
  const drop=L=>H(L+P)-H(L+Q);
  const C=drop("10"),K=drop("11")-C-2n;
  function sq(md=null,r=0){if(n===0){return (md===0&&r>0?0n:md===1&&r>0?0n:drop("1")**2n);}
   let out=0n;
   for(let d=0;d<2;d++){
    if(r>0&&d!==md||r>n)continue;
    const j=Math.max(r,1),v=BigInt(r===0?d:md?2**r-1:0),scale=1n<<BigInt(j);
    const [P0,S1,S2]=moments(n-j,w-j*d),f=K*scale,c=K*v+C+2n*BigInt(d);
    out+=f*f*S2+2n*f*c*S1+c*c*P0;
   }
   return out;
  }
  U+=sq();
  if(b>a-1&&a===1)V+=sq(0,h-1);
  if(a-1>b&&b===0)V+=sq(1,h-1);
 }
 return Number(10n**12n*V/U)/1e12;
}
for(const m of [8,20,40,80])console.log(m,[1,2,3,4].map(j=>tail(m,j)));
```
