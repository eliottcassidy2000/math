# Exact common guard prices for the depth-nine value translation

The [known span-72 depth-nine pair](https://github.com/eliottcassidy2000/math/blob/c363a474abff5f4b4a56300637158120c21abf14/research/gilbreath-translated-hot-prime-cones-with-forced-interlopers.md) has trace (2,1,0,0,1,1,1,0,1,3) and consecutive-prime starts 21,139 and 264,739. It is a delayed *return* to heat; the first cell was already hot. The pair needs separate divisors at offset 12. Here is an exact test of a different question: what is the cheapest single residue class that would force every interloper on this same gap word?

The minimum even modulus is **223,092,870**, attained by x≡185,295,739. This uses the primes 2 through 23. The required offsets are 0,4,10,18,24,30,40,48,52,54,72. The odd-valued interlopers have common guards as follows:
```
3:  2,8,14,20,26,32,38,44,50,56,62,68
5:  6,16,36,46,66
7:  22,64
11: 42
13: 34,60
17: 28
19: 70
23: 12,58
```
The progression has no local prime-tuple obstruction: 2 through 23 avoid every required offset, and a larger prime cannot be covered by 11 forms. This is a conditional translation class, not an observed prime realization.

If the class must pass through 21,139, the minimum modulus instead jumps to **7,233,550,454,130**. Through 264,739 it is **20,387,130,573,810**. Consequently no second copy less than those respective displacements away from either known start can share a common divisor at every omitted site, regardless of primality. The local mark, not just the shape of the cone, determines the modulus price.

## Exact minimization

A prime guard selects one residue. It covers precisely the omitted offsets in that class, and none of the required offsets may share it. Use a bit-mask dynamic program for primes through 31, retaining only the smallest modulus producing each coverage mask. All primes at least 37 can cover *any* one remaining offset and no more: all relevant offsets are even and their span is 72, so coincidence would need a difference at least 2·37. Complete each mask using the smallest distinct large primes. This proves the bound over all primes, not just a cutoff. In the anchored case each omission can only use prime factors of the actual omitted value. Branch on an uncovered offset, using each of its prime factors in turn, and minimize the product exactly.

```js
const O=[0,4,10,18,24,30,40,48,52,54,72];
const J=Array.from({length:35},(_,i)=>2*i+2).filter(x=>!O.includes(x));
const isPrime=n=>{for(let p=2;p*p<=n;p++)if(n%p===0)return false;return n>1};
const small=[3,5,7,11,13,17,19,23,29,31], big=Array.from({length:300},(_,i)=>37+i).filter(isPrime);
const M=223092870,a=185295739;
let dp=new Map([[0,2]]);
for(const p of small){
 const opts=[];
 for(let r=0;r<p;r++)if(O.every(j=>(r+j)%p)){
   let m=0;J.forEach((j,i)=>{if((r+j)%p===0)m|=1<<i;});if(m)opts.push(m);
 }
 const next=new Map(dp);
 for(const [m,v] of dp)if(v*p<=M)for(const j of opts){
   const k=m|j;if(v*p<(next.get(k)??Infinity))next.set(k,v*p);
 }
 dp=next;
}
let best=M+1;
for(const [m,q] of dp){let k=0,v=q;for(let i=0;i<J.length&&v<=M;i++)if(!(m>>i&1))v*=big[k++];best=Math.min(best,v);}
if(best!==M||!O.every(j=>small.filter(p=>M%p===0).every(p=>(a+j)%p))||
 !J.every(j=>small.some(p=>M%p===0&&(a+j)%p===0)))throw Error('free');
function factors(n){const out=[];for(let p=2;p*p<=n;p++)if(n%p===0){out.push(p);while(n%p===0)n/=p;}if(n>1)out.push(n);return out;}
function anchored(x){
 const edges=J.map(j=>factors(x+j));let ans=10n**40n;
 function go(S,q){
  if(q>=ans)return;
  const live=edges.filter(e=>!e.some(p=>S.includes(p))).sort((a,b)=>a.length-b.length);
  if(!live.length){ans=q;return;}for(const p of live[0])go([...S,p],q*BigInt(p));
 }
 go([2],2n);return ans;
}
if(anchored(21139)!==7233550454130n||anchored(264739)!==20387130573810n)throw Error('anchored');
```

As a separate finite check, sieving all starts through 30,000,000 finds only the two previously known prime blocks with this exact gap word. The free-wheel minimum and anchored displacement bounds do not depend on that finite check.
