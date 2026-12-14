# The two-toll wall has a small-prime obstruction

Let the top tape be the consecutive odd-prime half-gaps, starting at 3. A positive cell owns a unique larger-parent route whose skipped sibling heights are its tolls. We separate an all-depth theorem for arrivals only two units below their origin from a finite scan for the height-five tier.

## All-depth two-toll obstruction

Suppose a raw source H≥4 arrives at an orange wall cell of height H−2. Let q be an odd prime divisor of H−1. Then the arrival is impossible whenever the prefix through the target contains a wall cell of height **1 at depth at least 2q−2**. If that milestone itself has a wholly binary prefix, the exclusion holds at every depth.

1. There must be exactly two units of toll, and the first is paid immediately because every raw half-gap is positive. If both are paid in the first step, all subsequent skipped siblings are zero. By the triangular route inverse the entire row-one base of the wall cone would be divisible by H−2. Its entry at index 1 is |2−1|=1. The earlier wall (depths zero and one) is binary.
2. Otherwise the positive tolls are 1,1. Up to the second toll the route stays at H−1 after its first step and skips zeros. Its pre-second-payment row-one base is divisible by H−1, so all adjacent top gaps in that support agree modulo H−1. The first pair is 1,H in either order; hence **every raw half-gap there is 1 modulo q**. The underlying consecutive primes then advance by 2 modulo q. A block of 2q primes contains two multiples of q, impossible even if one is the exceptional prime q itself. The pre-payment cell at row t has t+2 primes in its support, so t≤2q−3 and the payment enters row d≤2q−2.
3. The rest is a zero-toll suffix at H−2. Its row-d base, and hence every wall cell from d through the target, is divisible by H−2. The claimed milestone contradicts that.

The route-inverse divisibility is the [signed triangular gcd identity](https://github.com/eliottcassidy2000/math/blob/1fa790f1cf27346364f8b7eb8986648dcce4313d/research/gilbreath_forced_gcd_tolls_and_low_prime_origins_20261214.md): restore removed extreme top entries one at a time using their sibling reads, with coefficient ±1 after fixing the actual comparison signs. This extends the [height-four wheel method](https://github.com/eliottcassidy2000/math/blob/0d299f1b83b236449e9f91cf680c8d4c4f7c5717/research/gilbreath_height_four_prime_wheel_extinction_20261214.md), and is not restricted to a first failure.

**Corollary.** If H−1 has an odd prime factor ≤199, the wall never receives H−2 from H. Initial differencing gives a binary prefix through depth 398, including an adequate height-one milestone for each such prime. In particular, source 6 cannot reach height 4 at the wall; this leaves heights 2 and 3 from source 6 open. A single total unit is likewise never sufficient (point 1 with H−1 instead of H−2). No similar odd-prime obstruction is asserted when H−1 is a power of two.

## Height five: excluded through wall depth 98,222,284 without building the triangle

At an orange wall target of source 5, height 3 is impossible by the row-two entry 1. The remaining height-2 branch has tolls (1,1), a zero bridge at 3, and a final 1 after the last odd wall depth s. Its pre-payment row-one block is entirely 1 modulo 3 and has length at least s, as in the [mixed-modulus separator](https://github.com/eliottcassidy2000/math/blob/a478293dbbd1c48ce5a2eded15a15adc7e6cdd8e/research/gilbreath_small_origins_mod_three_and_last_charge_blackout_20261214.md) and [linear census](https://github.com/eliottcassidy2000/math/blob/36bd981d6514f31aa8474d14da926d46b45bb17f/research/gilbreath_height_five_mod_three_bridge_linear_census_20261214.md).

An odd-only segmented sieve to 2,000,000,000 gives 98,222,287 primes including 2. The longest residue-one block in the first-difference row has 22 entries, attained uniquely from prime 1,847,000,957 to prime 1,847,001,389. Depth 23 of the wall is a 1, ending at prime 101, and every earlier wall cell is binary. Thus no later wall target whose base ends by prime 1,999,999,973 can have a source of height five. The largest depth is 98,222,284: a depth-N half-gap apex uses N+2 consecutive odd primes beginning at 3. This excludes one origin tier, not Gilbreath under all origins. The sieve keeps only the current segment and residue-run counters.

## Reproduction (JavaScript)

```js
function scan(X, segment=1<<22){
 const lim=Math.floor(Math.sqrt(X)), small=new Uint8Array(lim+1), primes=[];
 for(let p=3;p<=lim;p+=2)if(!small[p]){primes.push(p);if(p*p<=lim)for(let x=p*p;x<=lim;x+=2*p)small[x]=1;}
 let pi=1, prev=0, oldGap=0, run=0, max=0, maxima=[], runStart, q2=0;
 let first=[]; const at=[];
 for(let lo=3;lo<=X;lo+=2*segment){
   const n=Math.min(segment,Math.floor((X-lo)/2)+1), stop=lo+2*(n-1), buf=new Uint8Array(n);
   for(const p of primes){
     if(p*p>stop)break;
     let j=Math.max(p*p,Math.ceil(lo/p)*p);if(!(j%2))j+=p;
     for(j=(j-lo)/2;j<n;j+=p)buf[j]=1;
   }
   for(let j=0;j<n;j++)if(!buf[j]){
     let v=lo+2*j;pi++;if(v<1000)first.push(v);
     if(prev){
       let g=(v-prev)/2;
       if(oldGap && Math.abs(g-oldGap)%3===1){
         if(!run)runStart=q2;
         run++;
         if(run>max){max=run;maxima=[{start:runStart,end:v,pi}];}
         else if(run===max)maxima.push({start:runStart,end:v,pi});
       }else run=0;
       oldGap=g;
     }
     q2=prev;prev=v;
   }
 }
 let a=first.slice(1).map((p,i)=>(p-first[i])/2), wall=[];
 for(let i=0;a.length;i++){wall.push(a[0]);a=a.slice(1).map((v,j)=>Math.abs(v-a[j]));}
 let s=wall.findIndex((v,j)=>j>max&&v===1);
 if(s<0||wall.slice(0,s+1).some(x=>x>1)) throw Error("initial validation");
 return {X,pi,max,maxima,s,sPrime:first[s+1],maxWall:Math.max(...wall.slice(0,s+1)),last:prev};
}
const wanted={X:2000000000,pi:98222287,max:22,maxima:[{start:1847000957,end:1847001389,pi:91066135}],s:23,sPrime:101,maxWall:1,last:1999999973};
if(JSON.stringify(scan(wanted.X))!==JSON.stringify(wanted)) throw Error("scan mismatch");
const ps=[];
for(let i=3;ps.length<450;i+=2)if(ps.every(p=>p*p>i||i%p))ps.push(i);
let v=ps.slice(1).map((p,i)=>(p-ps[i])/2), wall=[];
while(v.length){wall.push(v[0]);v=v.slice(1).map((p,i)=>Math.abs(p-v[i]));}
if(wall.slice(0,399).some(x=>x>1))throw Error("nonbinary prefix");
for(const p of ps.filter(p=>p<=199)){
  const d=wall.findIndex((x,i)=>i>=2*p-2&&x===1);
  if(d>398||d<0)throw Error(p);
}
```
