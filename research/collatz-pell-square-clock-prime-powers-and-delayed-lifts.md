# Exact prime-power clocks for the fixed-pair Pell square

This extends the [prime-level true period](https://github.com/eliottcassidy2000/math/blob/b12a33690a3e2d173e238770a419b9f9a4296e27/research/collatz-pell-square-true-period-and-shared-reader-quotient.md) to every prime power, including the ramified places. It complements the [return-ball screen](https://github.com/eliottcassidy2000/math/blob/94110e27712390abe8cd6b9e16047cc18077d5b7/research/collatz-pell-return-ball-exact-prime-power-square-screen.md): that work tests whether a fixed class has a square in its image, while this determines the exact finite exponent register on which the square **value** depends. The third-join exclusion remains 75 on the whole initial ascent.

Let $s^2=6$, $S=1+s$, $U=5+2s$, $W=U^2$, and define $u_e+v_e s=SU^e$. The least period of $v_e^2\bmod p^a$ is as follows.

- If $p\ge5$, put $d_p=\operatorname{ord}_{p}(W)$ in the quadratic residue algebra. Let $c_p$ be the minimum of the valuations of the two coefficients of $W^{d_p}-1$. Then the period is $d_p p^{\max(0,a-c_p)}$.
- At 3 it is $3^{\max(1,a-1)}$: the clock does **not** grow from 3 to 9.
- At 2 it is 1 for $a\le3$ and $2^{a-2}$ for $a\ge4$.

The periods for composite moduli are the least common multiples of the prime-power periods. A Boolean square flag may forget still more; one must actually reduce that flag to its own cyclic period before dropping a shared digit.

## Odd unramified places

Use the integer identity
```
24 v_e² = S² W^e + conj(S)² W^(−e) − 2 Norm(S).
```
If a shift k is a period, compare at e=0 and e=1. This forces $S^2(W^k-1)(W-W^{-1})=0\bmod p^a$. For $p\ne5$, $S$ is a unit and so is $W-W^{-1}$: modulo p the two split coordinates of $W$ are inverse, so a zero in one coordinate would give $W^2=1$ outright. But $W^2-1=4800+1960s$ has coefficient gcd 40. Thus $W^k=1$, and the converse follows from the identity. At 5, work in the split coordinate with $s\equiv1\bmod5$. Already the e=0 comparison is $(W^k-1)(S^2-\overline S^{\,2}W^{-k})=0$. The second factor is a unit because $S$ is a unit and $\overline S$ is not. The first factor vanishes in that coordinate and then in the other because $W$ has norm one. This proves the same order formula at 5.

For the lifting factor, if $Z=1+p^cH$ with at least one coefficient of $H$ a unit and $c\ge1$, the binomial expansion of $Z^p-1$ has leading term $p^{c+1}H$. Every other term has higher valuation. Raising to a power coprime to p leaves c unchanged by the same argument. This works even in the split algebra because the valuation used is the minimum of the two coefficient valuations. It gives the stated exact factor.

The exhaustive odd-prime scan through 250,000 finds only 7 and 523 with $c_p>1$ there. Both have $c_p=2$: $d_7=4$, $d_{523}=87$, and the first nonconstant coefficients modulo their cubes are $4\cdot7^2$ and $163\cdot523^2$, respectively. In particular, a square-value check mod 49 costs no new phase digit beyond the mod-7 **square** clock. This explains why the first-lift test can sharpen arithmetic without increasing that shared register.

## Ramified places

At 3 the square sequence modulo 3 is the primitive word $(1,1,0)$. For a putative period k we therefore require $3\mid k$. Use the normalized ramified valuation $v_s(s)=1$, $v_s(3)=2$. Since $W^3-1=470448+192060s$, its valuation is 5. Cubing a unit with deficit of valuation at least 5 raises the deficit valuation by exactly two (expand the cube), and a power coprime to 3 does not change it. Therefore $v_s(W^k-1)=2v_3(k)+3$. In the identity for the difference at e and e+k, the other factor is $S^2W^e-\overline S^{\,2}W^{-e-k}$, divisible by $s$ for every e. At e=0 its valuation is exactly one: $S^2-\overline S^{\,2}=4s$, and the correction has valuation at least 5. Dividing by 24, of $v_s$-valuation two, proves that the minimum of $v_3(v_{e+k}^2-v_e^2)$ is $v_3(k)+1$ when $3\mid k$, yielding the exact period.

At 2 the two state coordinates are odd. For $t=v_2(k)\ge1$, write $U^k=A+Bs$. Starting from $U^2=49+20s$ and using squaring gives $v_2(B)=t+1$ and $v_2(A-1)>t+1$. An odd multiple of the exponent preserves these bounds by the binomial expansion. Consequently $v_2(v_{e+k}-v_e)=t+1$ and $v_2(v_{e+k}+v_e)=1$, uniformly in e. Below mod 16 every odd square is 1 mod 8; at mod 16 the primitive repeating word is $(1,1,9,9)$, so odd shifts cannot be periods thereafter. This proves sharpness at every depth.

Archive draws: [October ramified Pisano attachment](https://github.com/eliottcassidy2000/math/commit/94f5716c76a1056590bd70acd8cefc15f41654f2) motivates measuring the first growing layer independently of the residue period; [June constrained-lift spacing](https://github.com/eliottcassidy2000/math/commit/abc366678e7755a8943aa940afa50494fa5239b4) motivates counting only separable addresses; [August all-order cusp lifting](https://github.com/eliottcassidy2000/math/commit/6f2947ecc06ff4cff07d2519a645dde41cce9272) motivates proving that the first nonvanishing jet stays the first at every later lift. No conjectural claim in those other settings is used.

## Replay of least periods and exceptional primes

```js
const mod=(a,m)=>(a%m+m)%m;
const mul=([a,b],[c,d],m)=>[mod(a*c+6n*b*d,m),mod(a*d+b*c,m)];
const pw=(x,k,m)=>{let y=[1n,0n];for(;k;k>>=1n,x=mul(x,x,m))if(k&1n)y=mul(y,x,m);return y;};
const W=[49n,20n],U=[5n,2n];
function one(x){return x[0]===1n&&x[1]===0n;}
function fac(n){let a=[];for(let d=2;d*d<=n;d++)if(n%d===0){a.push(d);while(n%d===0)n/=d;}if(n>1)a.push(n);return a;}
function order(p){
 const q=BigInt(p);
 let x=6n,z=1n;for(let k=(q-1n)/2n;k;k>>=1n,x=x*x%q)if(k&1n)z=z*x%q;
 let n=(p-(z===1n?1:-1))/2;
 for(const f of fac(n))while(n%f===0&&one(pw(W,BigInt(n/f),q)))n/=f;
 return n;
}
function sqperiod(p,h){
 const m=BigInt(p)**BigInt(h),x0=[1n,1n];let z=x0,s=[];
 do{s.push(z[1]*z[1]%m);z=mul(z,U,m);}while(z[0]!==1n||z[1]!==1n);
 let d=s.length;for(const f of fac(d))while(d%f===0&&s.every((x,i)=>x===s[i%(d/f)]))d/=f;return d;
}

for(const [p,ks,expect] of [
 [2,9,[1,1,1,4,8,16,32,64,128]],
 [3,8,[3,3,9,27,81,243,729,2187]],
 [5,5,[2,10,50,250,1250]],
 [7,4,[4,4,28,196]],
 [13,4,[7,91,1183,15379]],
 [31,3,[16,496,15376]],
 [41,3,[21,861,35301]]
])for(let a=1;a<=ks;a++)if(sqperiod(p,a)!==expect[a-1])throw Error("period");
const lim=250000,Sieve=new Uint8Array(lim+1),hits=[];
for(let p=2;p<=lim;p++){
 if(Sieve[p])continue;
 if(p*p<=lim)for(let j=p*p;j<=lim;j+=p)Sieve[j]=1;
 if(p<5)continue;
 const d=order(p),q=BigInt(p);
 if(one(pw(W,BigInt(d),q*q))){
  if(one(pw(W,BigInt(d),q**3n)))throw Error("depth");
  hits.push([p,d]);
 }
}
if(JSON.stringify(hits)!=="[[7,4],[523,87]]")throw Error("exception bank");

```

## The large marked denominator prime: one seed digit per exponent digit

For the fixed pair write $P=14755320499$, $J=3^{20}$, $K=92064214136$ and $B(e)=(8Jv_e^2+K)/P$. The [four integrality classes](https://github.com/eliottcassidy2000/abstract-structures/blob/78783b0492138447b9696b81106d292f45a2fc85/concepts/guarded-computation/collatz-third-square-join-61-common-pell-phases.md) are $e=e_0+(P-1)t$. On **each** of them the seed map is a $P$-adic isometry onto $\mathbb Z_P$:
$$
v_P\!\left(B(e_0+(P-1)t)-B(e_0+(P-1)t')\right)=v_P(t-t').
$$
In particular each residue of B at this special place occurs on every base branch. The local tests at P can be tested directly on the seed coordinate, without dropping the shared states for primes whose clock periods have a P factor.

Indeed $U^{P-1}\equiv1+P\cdot5267276133s\bmod P^2$, so the s coefficient of $U^{(P-1)(t-t')}$ has valuation $1+v_P(t-t')$, by the binomial argument above. The constant coefficient minus one has higher valuation: the norm is one and the constant coefficient plus one is a unit. All four base states have nonzero u and v mod P, and multiplication by $U^{P-1}$ preserves those residues. Thus the v-coordinate difference has valuation $1+v_P(t-t')$, the sum is a unit, and division by P gives the identity. Finite injectivity at every depth implies bijectivity, and the finite bijections are compatible. More specifically, any fixed compatible exponent constraint of period coprime to P still permits all of these local seed values, by applying CRT on t. This does not assert a global square, or that arbitrary periods coprime only to the other clock primes can be ignored.

```js
const P=14755320499n, M=P*P, J=3n**20n,K=92064214136n;
const R=pw(U,P-1n,M);
if(R[0]!==1n||R[1]!==5267276133n*P)throw Error("seed lift");
const A=[4920977179n,13043710528n,5666050279n,12298637428n];
const slope=[24773924n,14730546575n,14730546575n,24773924n];
function seed(e){
 const [u,v]=mul([1n,1n],pw(U,e,M),M),z=mod(8n*J*v*v+K,M);
 if(z%P||u%P===0n||v%P===0n)throw Error("base");
 return z/P;
}
A.forEach((e,i)=>{if(mod(seed(e+P-1n)-seed(e),P)!==slope[i])throw Error("slope");});
```
