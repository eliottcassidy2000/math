# First odd parity resolver for the length-31 marked rays: 131071

For each of the five oriented Pell starter pairs in the [third-square veto](https://github.com/eliottcassidy2000/math/blob/407778ba39a2da1b3eed2781285965f0f272dc5a/research/collatz-length31-moving-263-clock-and-joint-485-veto.md), the least odd modulus distinguishing even and odd marked-stride exponents is **131071**. With the positive-Y reduced representative, the single shifted seed character χ(n−21) is −1 at even exponents and +1 at odd exponents, on all five rays. The opposite orientation reverses the bit. There are exactly 264 working shifts modulo 131071 allowing either uniform polarity; 21 is the smallest nonnegative shift. This is a mark on the exponent, not a claim about cooling itinerary or time-to-drop.

The stride is g=ε^(2^15·3^8). For an odd unramified prime p its order divides p−1 or p+1, so an even order of g needs one of these to be divisible by 2^16. The only smaller prime candidate is 65537, where g is the identity. At a ramified odd prime the norm-one group has order dividing 2p, again leaving odd order after applying the stride. Higher prime powers add only odd order. Hence the even and odd exponents occupy the same states for any joint bank of smaller odd moduli. Extra odd precision needed for an exact coordinate division does not change that argument.

At p=131071, g=71856√678 and g²=−1. With N=X²−678Y² this sends X² to N−X², toggling the sign of 2X²−N each step. Since p≡3 mod 4, the character of that centered quantity changes sign whenever nonzero. The replay gives the two seed residues for each positive-Y starter and the uniform shift census.

If the orientation is omitted, even the full repair residue board cannot recover the named parity at any finite modulus. In each pair the negative-Y starter is g times the conjugate of the positive-Y starter (the marking offsets sum to the stride exponent); h↦1−h preserves X² and Y² and interchanges even and odd. At finite precision any signed exponent phase has arbitrarily large positive representatives. Thus the observable bit is index parity XOR orientation. This is a local result, not a Collatz proof.

```js


const D=678n, e=[677n,26n], t=214990848n,U=65536n,V=6561n;
const mod=(x,p)=>(x%p+p)%p;
function mul([x,y],[a,b],m){return [mod(x*a+D*y*b,m),mod(x*b+y*a,m)]}
function pow(x,k,m){let a=[1n,0n];for(;k;k>>=1n){if(k&1n)a=mul(a,x,m);x=mul(x,x,m)}return a}
function eg(a,b){if(!b)return [a,1n,0n];let [g,x,y]=eg(b,a%b);return [g,y,x-(a/b)*y]}
const cases=[[[298844,8159],85943717,71,7,152832669],[[298844,-8159],129047131,71,7,123127940],[[362884,11361],15498813,31,28,108],[[362884,-11361],199492035,31,28,116],[[640864,23251],91478888,7,68,0],[[640864,-23251],123511960,7,68,1],[[3150820,120737],22069429,7,20,1],[[3150820,-120737],192921419,7,20,0],[[214628,161],185840597,5,2,1],[[214628,-161],29150251,5,2,0]];


function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
if(!prime(131071)||prime(65535)||!prime(65537)||pow(e,t,65537n).join()!=="1,0")throw Error("small candidates");
const p=131071n,g=pow(e,t,p);
if(g.join()!=="0,71856"||mul(g,g,p).join()!=="131070,0")throw Error("order");
const rows=cases.map(([r,h])=>{
 const W=mul(r.map(BigInt),pow(e,BigInt(h),p),p);
 const n=X=>Number(mod((32n*X*X*eg(U,p)[1]**2n-85n)*eg(113n,p)[1],p));
 return [n(W[0]),n(mul(W,g,p)[0])];
});
for(let i=0;i<cases.length;i+=2)if(cases[i][1]+cases[i+1][1]!==Number(t)||rows[i].join()!==rows[i+1].slice().reverse().join())throw Error("reflection");
const P=Number(p),A=rows.filter((_,i)=>i%2===0);const ch=new Int8Array(P);ch.fill(-1);ch[0]=0;
for(let i=1;i<P;i++)ch[i*i%P]=1;
let J=[];
for(let c=0;c<P;c++)for(const s of [-1,1])if(A.every(([a,b])=>ch[(a-c+P)%P]===s&&ch[(b-c+P)%P]===-s))J.push([c,s]);
if(J.length!==264||J[0].join()!=="21,-1")throw Error("shift census");
return A;
```
