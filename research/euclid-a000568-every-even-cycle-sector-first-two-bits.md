# Every even cycle-count sector of A000568 begins with the same totient read

Continue [Cauchy's seventh-bit mark](https://github.com/eliottcassidy2000/math/blob/688225372c5b2d00fe55bb55410d71cba3172b90/research/cauchy-a000568-seventh-bit-marked-edge-and-two-character.md) and the [Coxeter-leg valuation](https://github.com/eliottcassidy2000/math/blob/7159b70589a2d4d7e9e3c02d58af00877b47e0d5/research/euclid-a000568-low-bits-coxeter-level-eleven.md). The mechanism is distinct from the [prime-length module atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/0c146f4559ccec938888f6ba481c012d293b9a1b/concepts/marked-path-jet-comparison/tournament-prime-length-rotation-module-test.md): this is a sum over all sectors with a given cycle count, not a classification of fixed boards.

Let n,c be even, 2≤c≤n−2. Let U_c(n) denote the c-cycle contribution to the Burnside sum for A000568(n)/2^(n/2), evaluated in 2-adic integers, and put
```
delta_c = c(c−2)/2 − v₂((c−1)!)
m = n−c+2.
```
Then the whole sector is divisible by 2^delta_c, and its first bit after division by that factor is phi(m)/2 mod 2. Thus it repeats the leading bit of the normalized full order-m sequence; in particular it is 1 iff m=4 or m=2 p^j for a prime p≡3 mod 4. This is not a relation between whole A000568 terms or modular-form coefficients.

For an odd partition with c parts, the valuation is c(c−2)/2 plus sum of gcd−1 over pairs, minus sum of v₂(multiplicity factorials). If a part a≥3 occurs t≥2 times, its own pairs already pay at least 2 binom(t,2)−v₂(t!), which is ≥1. Each other nontrivial gcd costs at least 2. Let z be the number of singleton cycles (parts equal to 1). Since n>c, z≤c−1. The minimum valuation therefore occurs exactly for z=c−1 or c−2, with remaining lengths distinct and coprime: these are the only z attaining v₂(z!)=v₂((c−1)!). There is one partition with c−1 singleton cycles, and phi(m)/2−1 partitions with c−2: unordered coprime splits of m, excluding the split 1+(m−1). Each contributes one to this bit. The criterion for phi(m)/2 odd follows by factoring the even number m.

## The second bit, including rare repeated 3s

Write o=set of odd parts of factorials, i.e. o(j)=j!/2^v₂(j!). For c≥4 the full two-bit read is
```
U_c(n)/2^delta_c =
  o(c−2)(m−1)[c−1+phi(m)/2−1]
  + 2·[1(n=c+4) + 1(c≡0 mod 4)(R_3+R_4)]  mod 4,
```
where R_h counts h distinct pairwise coprime odd integers ≥3 with sum n−c+h. For the leading diagrams the odd product of the remaining parts is m−1 modulo 4 in either type, and inversion of an odd integer modulo 4 is the identity. The c−1 type has an additional factor c−1 from its factorial. Exactly one extra valuation unit can arise by duplicating 3 with c−2 singleton cycles (n=c+4); distinct lengths cannot pay just one gcd unit. Or it arises by going down to z=c−3 or c−4, exactly when c≡0 mod 4, in which case every remaining length must be distinct and coprime. Other profiles cost at least two.

In particular for six cycles, no sector contribution at all occurs before bit 10 for even n≥8. Through bit 11 the contribution is
```
512·(−1)^(n/2)·phi(n−4)/2 + 1024·1(n=10)  mod 2048.
```
(The exceptional order n=c is excluded throughout.) The formula separates this six-cycle first arrival from lower cycle sectors that may also supply those bits.

## Independent finite replay

The following directly enumerates odd partitions against the formula for 243 even (c,n) combinations, c=4,...,20 and n≤66.

```js
const check = ()=>{let gcd=(a,b)=>b?gcd(b,a%b):a, v2=n=>{let v=0;while(n%2===0){v++;n/=2;}return v},o=n=>{let a=1;for(let i=1;i<=n;i++)a=a*(i/2**v2(i))%4;return a};let test=0;for(let c=4;c<=20;c+=2)for(let n=c+2;n<=66;n+=2){let m=n-c+2, ph=0;for(let i=1;i<m;i++)ph+=+(gcd(i,m)===1);let act=0,base=c*(c-2)/2,delta=base-Array.from({length:c-1},(_,i)=>v2(i+1)).reduce((a,b)=>a+b,0);let lead=o(c-2)*(m-1)*(c-1+ph/2-1), tri=0;const rec=(rem,L,k,parts,fn)=>{if(!k){if(!rem)fn(parts);return;}for(let p=L;p*k<=rem;p+=2)rec(rem-p,p,k-1,[...parts,p],fn);};if(c%4===0)for(let h of [3,4])rec(n-c+h,3,h,[],a=>{if(a.every((x,i)=>a.slice(0,i).every(y=>gcd(x,y)===1)))tri++;});
const norm=x=>((x%4)+4)%4;rec(n,1,c,[],a=>{let mult={},w=0,d=1;for(let i=0;i<c;i++){d=d*a[i]%4;mult[a[i]]=(mult[a[i]]??0)+1;for(let j=0;j<i;j++)w+=gcd(a[i],a[j])-1;}for(let t of Object.values(mult)){for(let j=1;j<=t;j++)w-=v2(j);d=d*o(t)%4;}w+=base-delta;if(w<0)throw Error("negative");if(w<2)act+=d*2**w;});let exp=lead+2*(tri+(n===c+4));if(norm(act)!==norm(exp))throw Error(JSON.stringify({c,n,act,exp,tri}));test++;}return test;};
if(check()!==243)throw Error("missing cases");
```
