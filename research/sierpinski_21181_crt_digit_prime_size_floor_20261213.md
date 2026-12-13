# A cover for 21,181 would need a prime above 2.94 quadrillion

[Weil's CRT-digit argument](https://github.com/eliottcassidy2000/math/commit/21b262a0053e41e80279020b25b5c207f1c2d7af) gets a large **number** of primes from one uniquely covered residue. Here a progression sieve upgrades that argument to an independent bound on the **size** of a necessary prime.

Put k=21181, n₀=−28 and P=k+2^28=268456637. Trial division certifies P and ℓ=9,587,737 prime; P−1=28ℓ and 2^28≠1 mod P, so ℓ divides ord_P(2). In any finite prime cover, P is the only prime at n₀ and must appear. In the common exponent period, vary the low base-ℓ digit while keeping all other CRT digits fixed. A prime hitting a changed digit must have order divisible by ℓ, or it would also hit n₀. It can hit only one value of the digit. Hence the cover must contain ℓ distinct primes q≡1 mod ℓ, including P. All are odd, hence q≡1 mod 2ℓ.

Now sieve the progression q=19,175,474 t+1 through t=153,392,237 by all primes ≤2^24. This is an *upper bound on available primes*, not a primality count. Exactly 9,587,736 entries survive with 1≤t<153,392,237, one short of the demanded 9,587,737. Thus the largest prime of any cover is at least **2,941,368,852,395,339**. This is over sixteen times the direct spacing bound 2ℓ²+1. Primes at the sieve cutoff cannot equal any entry, because 2^24<2ℓ+1. The prime ℓ itself never divides an entry. Nothing here finds a positive-exponent prime, forbids every finite cover, or resolves 21,181.

## Exact replay (JavaScript)

```js
const ell=9587737, M=2*ell, N=153392237, B=1<<24;
const S=new Uint8Array(B+1).fill(1);S[0]=S[1]=0;
for(let p=2;p*p<=B;p++)if(S[p])for(let j=p*p;j<=B;j+=p)S[j]=0;
function inv(a,p){let old=p,r=a%p,s=0,t=1;while(r){let q=Math.floor(old/r);[old,r]=[r,old-q*r];[s,t]=[t,s-q*t]}if(old!==1)throw Error("not unit");return (s+p)%p}
const bad=new Uint32Array((N>>>5)+1);bad[0]=1;
let pc=0;
for(let p=3;p<=B;p+=2)if(S[p]&&M%p!==0){
 let a=p-inv(M,p);
 if((M*a+1)%p!==0)throw Error("inverse");
 for(let t=a;t<=N;t+=p)bad[t>>>5]|=1<<(t&31);
 pc++;
}
let total=0, before=0, first=0,counts=[];
for(let t=1;t<=N;t++){
 if(!(bad[t>>>5]&(1<<(t&31))))total++;
 if(t%(1<<24)===0)counts.push([t,total]);
 if(total===ell&&first===0){before=total-1;first=t;}
}
const isPrime=n=>{for(let p=2;p*p<=n;p++)if(n%p===0)return false;return n>=2;};
const P=21181+2**28;
if(!isPrime(ell)||!isPrime(P)||P!==28*ell+1||2**28%P===1)throw Error("CRT seed");
if(first!==153392237||before!==ell-1||pc!==1077869)throw Error("count");
console.log({M,N,B,pc,first,before,lower:String(BigInt(M)*BigInt(first)+1n),counts});
```
