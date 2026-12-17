# Three proof tests from the first 42 naturals

The numbers below select three different observables. The agreement or failure is proved for each observable separately.

## 1. A common negative sign for the doubling and Fibonacci clocks

The [two-sheet multiplication tables](https://github.com/eliottcassidy2000/math/blob/6a4ae5ca05bd35865282086ccafb6d9a262a083f/01-canon/theorems/THM-4792-two-sheets-mod-odd-m-merged-centre-reflections-unit-shift-and-alternation-classification.md) use the scalar event 2^t=−1. The [Pisano/involution note](https://github.com/eliottcassidy2000/math/blob/6a4ae5ca05bd35865282086ccafb6d9a262a083f/01-canon/theorems/THM-486-involution-modulus-is-pisano-modulus.md) suggests asking for the analogous matrix event Q^t=−I, for Q=[[1,1],[1,0]]. Require these at the **same** t.

In a cyclic group of even order L, the only possible exponents for its unique element of order two are L/2 modulo L. Thus over an odd modulus, if both signs occur separately, they occur together exactly when the two period lengths have the same positive 2-adic valuation. Indeed the odd multiples of L1/2 and L2/2 intersect exactly in that case; their intersection consists of odd multiples of lcm(L1,L2)/2. This applies even though the ambient matrix group is nonabelian, since powers of this *one* matrix form a cyclic subgroup.

Over odd prime powers a clock's order changes from its mod-p order only by a power of p: both reduction kernels are p-groups. At the halfway exponent the sign, if present mod p, lifts: the quotient by the desired central sign lies in the reduction kernel and has square I, so is the identity. Conversely a sign upstairs implies one downstairs. Consequently the prime checks for the two clocks are: every prime factor must allow both signs, and all their individual period lengths must have **one shared positive 2-adic valuation**. Then the first common sign is half the lcm of the period lengths at the actual prime powers.

Among odd moduli 3 through 42 the successes (modulus: first common time) are **5:10, 13:42, 25:50, 37:342**. For example, mod 41 each sign happens on its own, at 10 and 20, but never together; their period lengths are 20 and 40. The smallest qualifying modulus with two distinct primes is 65, whose clocks first agree negatively at time 210. No other qualifying prime below 13 except 5 can form a smaller such modulus.

One infinite arithmetic lane follows without classification of all primes. For p≡13 or 37 mod 40, p≡5 mod 8, so 2 is a nonsquare and ord_p(2) has 2-adic valuation 2. Also 5 is a nonsquare mod p. The roots α,β of X²−X−1 over F_(p²) satisfy α^p=β and αβ=−1, hence α^(p+1)=−1, and likewise for β. Since p+1 has valuation 1, both root orders have valuation 2. The matrix therefore attains −I and its period valuation agrees with doubling. Any odd product of powers of primes in these two classes, optionally with a power of 5, shares a common sign. This is a local table statement, not a Collatz descent result.

## 2. Exact nonlinear lifetime of the maximum on a difference ring

The [cap-three single-contact atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-cap-three-single-contact-dyadic-delay.md) tracks binary Pascal pulses under absolute differences. In the cyclic absolute-difference system (the Ducci map, see [Breuer](https://doi.org/10.1017/S0004972719000212)), let the height cap be A≥2 and the ring length n≥2. Assume there is at least one interior value in 1,…,A−1.

A cell has value A after t steps **if and only if** the entire (t+1)-position initial backward interval takes values in {0,A} and its binary Pascal sum, after division by A, is 1. For necessity, an edge with output A has parents {0,A}. If a child interval takes values in {0,A} and includes any A, propagate from such an edge: output 0 forces equal parents, output A forces the opposite extremes. Thus the whole extended interval consists of extremes and still contains an A. Repeat up the cone. Conversely, on extremes the absolute difference is binary XOR, so the parity is the Pascal sum. The same reasoning allows repeated cyclic labels in an unrolled cone.

At t=n−1 every cone meets an interior value. Thus A dies by t=n−1, and this is sharp: place one A at an endpoint of an (n−1)-site interval and put the sole interior value outside that interval. The number of labelled initial rings attaining the sharp time is **(A−1)n·2^(n−2)**. Attainment forces exactly one interior entry, since the surviving cone at time n−2 has n−1 distinct cells. Choose its position and value; the unique eligible interval is then the rest of the ring. Its bit pattern must satisfy one nonzero binary linear equation (the two endpoint coefficients are 1), leaving exactly 2^(n−2) patterns. In cap 2 this is also the sharp time to enter {0,1} for rings with an initial 1. An unmarked two-level input is a different case. This is not a conclusion about the full infinite prime difference array.

## 3. The first marked cycle that the simplex metric misses

The [one-reversed-edge construction](https://github.com/eliottcassidy2000/math/blob/f50e47871fca577253088829ca5f23ee558481fb/research/strong-tournament-simplex-ambiguity-one-backward-edge.md) extends the old [near-transitive flip](https://github.com/eliottcassidy2000/math/blob/6a4ae5ca05bd35865282086ccafb6d9a262a083f/01-canon/theorems/THM-250-flip-formula.md). Take the [metric-identical cyclic 27-pair](https://github.com/eliottcassidy2000/math/blob/533b20bc2533a200b68ce733cd228a52a18f943f/research/circulant-27-interleaved-metric-fibers-exact-hamiltonian-path-separation.md), masks 34 and 2054. In the marked join use this one regular block, N−29 singleton blocks, and the two gate vertices. Cross-block edges point forwards except v→u. The equal squared skew matrices are preserved because the interblock operator is constant on each block and the regular internal block has zero row and column sums.

Let P_r be the number of simple directed r-vertex paths inside the 27-block, with P_0=1. The generating polynomial for cycles containing the marked edge is z²[(1+z)^(N−29)∑_r P_r z^r−1]. Cut at v→u: each optional singleton is either used or not, while the regular block is visited on precisely one list, possibly empty. Subtract the empty interior (there is no 2-cycle). The first discrepancy is at P_7, by 648; the P_8 discrepancy is 9072. This is independently checked by the rooted path recurrence below.

Thus for every order 29–42 (indeed all N≥29) these same-metric strong tournaments agree on counts of cycles through the marked edge up to length eight, and first differ by 648 at length nine. At order 42 the length-ten difference is **17496=24·27²**, coming from 9072+13·648. Deleting a singleton changes that length-ten difference by 648 but keeps the length-nine difference unchanged. This is a marked count: unmarked cycles need not agree at those earlier lengths.

## Replays

```js
const paths=()=>{
function counts(mask){
 const n=27, all=(1<<n)-1,dp=new Uint32Array(1<<26), P=[1,27];
 const has=(d)=>Boolean(mask&(1<<(Math.min(d,n-d)-1)))===(d<n-d);
 let incoming=0;for(let x=1;x<n;x++)if(has(n-x))incoming|=1<<x;
 dp[0]=1;
 const next=z=>{const b=z&-z,u=z+b;return u+((u^z) >>> (33-Math.clz32(b)));};
 for(let k=1;k<=7;k++){let total=0;
  for(let z=(1<<k)-1;z<1<<26;z=next(z)){
   let a=0,v=z<<1;
   for(let c=v&incoming;c;c&=c-1){const x=31-Math.clz32(c&-c);
    const m=((v>>>x)|(v<<(n-x)))&all;
    a+=dp[m>>>1];
   }dp[z]=a;total+=a;
  }P.push(27*total);
 }return P;
}
return [counts(34),counts(2054)];

};
if(JSON.stringify(paths())!=="[[1,27,351,4563,56862,678618,7747650,84455460,876785067],[1,27,351,4563,56862,678618,7747650,84456108,876794139]]")throw Error("rooted paths");
const atlas=()=>{
const gcd=(a,b)=>b?gcd(b,a%b):a, lcm=(a,b)=>a/gcd(a,b)*b;
const factor=n=>{const r=[];for(let p=2;p*p<=n;p++)if(n%p===0){let e=0;while(n%p===0){n/=p;e++;}r.push([p,e]);}if(n>1)r.push([n,1]);return r;};
const fib=n=>{let a=0,b=1%n,k=0,z=0,h=0;do{[a,b]=[b,(a+b)%n]; k++;if(!z&&!a)z=k;if(a===0&&b===n-1)h=k;}while(a!==0||b!==1%n);return [k,z,n>2?h:null];};
const ord=(a,n)=>{let v=1%n,k=0,h=0;do{v=v*a%n;k++;if(v===n-1)h=k;}while(v!==1%n);return [k,n>2?h:null];};
const Z=[1,2];while(Z.at(-1)<42)Z.push(Z.at(-1)+Z.at(-2));const zec=n=>{const z=[];for(let i=Z.length-1;i>=0;i--)if(Z[i]<=n){z.push(Z[i]);n-=Z[i];}return z;};
const PS=(n)=>{const parts=[];function rec(m,low,P){if(m===1){if(P.length&&n>=P.reduce((a,b)=>a+b,0))parts.push(P);return;}for(let j=low;j<=m;j++)if(m%j===0)rec(m/j,j,[...P,j]);}rec(n,2,[]);return parts;};
const out=[];
for(let n=1;n<=42;n++){
 const U=Array.from({length:n},(_,a)=>a).filter(a=>gcd(a,n)===1), phi=U.length,lambda=U.reduce((l,a)=>lcm(l,ord(a,n)[0]),1), inv=U.filter(a=>a*a%n===1%n).length;
 const [P,z,fm]=fib(n); const p=n>1&&n%2?ord(2,n):null;const v2=a=>{let e=0;while(a&&a%2===0){e++;a/=2;}return e;};
 const joint=p&&p[1]&&fm&&v2(p[0])===v2(P)?lcm(p[0],P)/2:null;
 out.push({n,F:factor(n),phi,lambda,inv,P,z,fm,p,joint,Z:zec(n),r:2**n.toString(2).replace(/0/g,'').length,PS:PS(n).length});
}
return out;

};
if(atlas().filter(x=>x.joint).map(x=>[x.n,x.joint].join(":")).join()!=="5:10,13:42,25:50,37:342")throw Error("clock table");
```
