# Exact CDF of the common Rule 150 birth limit at every dyadic point

The common limiting birth-time distribution at widths 2^k, 2^k+1 and 2^k+2 admits an **exact rational CDF algorithm**. This complements [the limiting distribution and its bounded density](https://github.com/eliottcassidy2000/math/blob/ed414f27fe6365964701bb469264e8cf8df8233b/research/rule150-dyadic-birth-time-common-absolutely-continuous-limit.md) and [the exact moments](https://github.com/eliottcassidy2000/math/blob/663ad941b6a6e4c77231fd216c3d86a4fe50c3b7/research/rule150-birth-time-moments-near-dyadic-widths.md). Use Hadamard's cumulative birth count G(n,T). For a positive dyadic x<3/2, let W be any power of two at least 4 with Wx integral. Put u=Wx−1 and

    A_W(x)=G(W,u)+2G(W+1,u)+G(W+2,u).

Then the limiting CDF is

    F(x) = 4 · [3A_W(x) − 20 − 1{x≥1}] / (67 W²).

The answer is independent of which eligible W is used. F(x)=0 for x≤0 and F(x)=1 for x≥3/2. In particular:

| x | 1/4 | 1/2 | 3/4 | 1 | 5/4 | 3/2 |
|---:|---:|---:|---:|---:|---:|---:|
| F(x) | 13/67 | 28/67 | 40/67 | 57/67 | 60/67 | 1 |

The recurrence computes dyadic inputs in O(log W) arithmetic operations. Monotonicity and the bounded density then give certified rational brackets at an arbitrary real input, by taking adjacent dyadic endpoints.

## The parity cut that removes both chart clocks

At a strict aligned endpoint the inclusive row budget is T=Wx−1. When the width scale doubles, the new inclusive budget is 2Wx−1, odd. **Both** parent charts then see exactly the original budget Wx−1: floor((2Wx−1)/2)=floor((2Wx−2)/2). There is no rounded-parent discrepancy. Thus the latest-born word inventory itself can be evaluated at a limiting CDF endpoint without estimating the fine scale.

Write C as the three-vector of cumulative counts at that budget and use the same matrix A as in the [moment recurrence](https://github.com/eliottcassidy2000/math/blob/663ad941b6a6e4c77231fd216c3d86a4fe50c3b7/research/rule150-birth-time-moments-near-dyadic-widths.md). Starting with the first doubling from W, one has

    C_new = A C_old − b(x)
    b(x) = (5 + 1{x≥1}, 5, 5),   0<x<3/2.

Indeed row zero has already been included at the new scale, so the five fixed chart overlaps are active. The three other overlaps at offset zero have double-birth rows 2W−1 and twice 3W−1. Only the first can be counted for x<3/2, and it enters at x=1. At offsets one and two all three double births are at 4W−1 and do not enter. These are [the published chart overlap clocks](https://github.com/eliottcassidy2000/math/blob/99c14b33379c6342c0f2dfd5415157099d3d5ef2/research/hadamard-rule150-sharp-all-width-horizontal-word-cutoff.md), with inclusive conventions kept.

Project by π=(1,2,1)/4, the dominant left eigenvector of A. Since πA=4π, the normalized projected count after infinitely many doublings is

    (π C_W − πb(x)/3) / W².

The remaining two modes of A have eigenvalues 2 and 0, hence vanish after normalization. The total number of words divided by W² tends to 67/48 on all three rays. Dividing gives F. The strict-endpoint convention does not change the limiting CDF because its density is bounded; nor does replacing normalization by W with normalization by the actual width W+i. At x=3/2, both additional offset-zero overlaps are included, and the same arithmetic at W=4 gives F(3/2)=1. This reobtains the support endpoint without inferring it from the much later last birth on the third ray.

At each recursion level in G, only the three adjacent widths W+i and at most two adjacent time counts arise; the three template phases similarly use a bounded number of states per level. Memoization therefore gives the logarithmic operation count. Integers can be kept exact throughout.

Archive lenses: [exact recurrence gaps](https://github.com/eliottcassidy2000/math/blob/763570bcfa83f155557fa0e6ed9fcaae2b4ab8ce/research/rule150-exact-language-recurrence-gap.md) motivated keeping the correct inclusive endpoint; [unrestricted translated windows](https://github.com/eliottcassidy2000/math/blob/9fcbe3f26903daf76e581f9b14ac4e41acf96d93/research/rule150-every-translated-window-with-endpoint-clock-states.md) contrast with this special aligned cut at which two parents merge; [the early/later Gilbreath fault budget](https://github.com/eliottcassidy2000/math/blob/756be9e7bf583c819428b105a81bcf54e0f54727/research/gilbreath-global-threshold-budget-for-every-distance.md) likewise isolates a shared block before paying correction terms. This is a moving-language first-birth distribution, not a stationary Rule 30 result.

## Exact integer replay

~~~js

const small=Array.from({length:6},()=>[]),sets=Array.from({length:6},()=>new Set());
for(let p=1n,t=0;t<=5;t++,p^=(p<<1n)^(p<<2n))for(let n=1;n<=5;n++){
 let z=p<<BigInt(n),mask=(1n<<BigInt(n))-1n;
 for(let j=0;j<2*t+2*n;j++,z>>=1n)sets[n].add(z&mask);
 small[n].push(BigInt(sets[n].size));
}
const mod=x=>(x+6)%3, pm=new Map(),gm=new Map();
function C(n,p){
 if(n===3n)return [1n,1n,2n][p];const k=n+":"+p;if(pm.has(k))return pm.get(k);
 const a=n/2n+1n,b=(n+1n)/2n+1n,u=C(a,mod(-p)),v=C(b,mod(1-p)),w=2n*(u<v?u:v)+1n;
 pm.set(k,w);return w;
}
function G(n,t){
 if(t<0n)return 0n;if(t===0n)return n+1n;if(n<=5n)return small[Number(n)][Number(t>5n?5n:t)];
 const k=n+":"+t;if(gm.has(k))return gm.get(k);
 const a=n/2n,b=(n+1n)/2n,u=t/2n,v=(t-1n)/2n;
 let z=G(a,u)+G(b,u)+G(a+1n,v)+G(b+1n,v)-5n;
 for(let i=0;i<3;i++)if(v>=C(a+1n,mod(-i))&&v>=C(b+1n,mod(1-i)))z--;
 gm.set(k,z);return z;
}
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function cdf(u,v){
 if(v<1n||(v&(v-1n)))throw Error("denominator must be dyadic");
 if(u<=0n)return "0";if(2n*u>=3n*v)return "1";
 let W=4n;while((W*u)%v)W*=2n;
 const t=W*u/v-1n,s=G(W,t)+2n*G(W+1n,t)+G(W+2n,t);
 const C=20n+(u>=v?1n:0n), a=4n*(3n*s-C),b=67n*W*W,z=gcd(a,b);
 return a/z+"/"+b/z;
}
const out=[cdf(1n,4n),cdf(1n,2n),cdf(3n,4n),cdf(1n,1n),cdf(5n,4n),cdf(3n,2n)];
if(out.join()!=="13/67,28/67,40/67,57/67,60/67,1")throw Error(out);
console.log(out);
~~~
