# The first uniformly faithful relay for 37643 is 3162011

The [coset test](https://github.com/eliottcassidy2000/math/blob/6c2ec8865bdcf79b1dedbafe5f4fe4de94f36cf6/research/fermat-collatz-pell-37643-relay-and-fold-test.md) gives an actual jump after 37643. Put p=37643. The first uniformly injective prime for the next digit is **3162011**; three smaller clocks have enough period but fold on admissible phases.

| Prime | Pell order | Folded phase e modulo order/p |
|---:|---:|---|
| 225859 | 2p | both phases |
| 752861 | 20p | 2, 7, 12, 17 |
| 2032721 | 54p | 13, 40 |
| 3162011 | 21p | none |

These are all prime clocks up to 3162011 with order divisible by p: a candidate must be ±1 mod p, and exact modular exponentiation gives the table. Phases for the smaller clocks really can occur in the family. At 752861 the cofactor 20 is coprime to the mandatory mod-3 phase and both parities are represented in the folded set. At 2032721 both listed phases are 1 mod 3 and have opposite parity; the odd part of the original exponent guard contains 3 only to the first power. At 225859 both parities fold. In any folded coset the read sees only 18822 addresses. Thus smaller primes may be useful on selected cells, but no smaller one reads the digit on every live coarse cell.

At 37643 the return U^(2·3137) is 1+32412·37643√6 mod 37643², and the coordinates are units on the read cosets. Take exponent step L=6·7·29·523·3137 while retaining the earlier coarse reads. The term 7 already comes from the 41 clock; accordingly the cofactor 21 of the new reader is frozen. The step has a nonzero digit slope at 37643 and generates the order-p factor at 3162011. The rung guard adds no p constraint, giving every phase on every actual fixed rung.

On the nested zero chain B ≡ 14582 mod 37643, the zero next digit, i.e. B ≡ 14582 mod 37643², selects **B ≡ 854472 mod 3162011** on both signed branches (full lower coordinates are in the replay). The two raw-square joins remain actual first meetings. This does not repair the previously identified branch ambiguity on the zero chain.

## Exact replay

```js
const U=[5n,2n],s=[6n,1n],p=37643n,A=14755320499n;
const md=(x,m)=>(x%m+m)%m;
const mul=(a,b,m)=>[md(a[0]*b[0]+6n*a[1]*b[1],m),md(a[0]*b[1]+a[1]*b[0],m)];
function pow(a,n,m){let z=[1n,0n];for(;n;n>>=1n,a=mul(a,a,m))if(n&1n)z=mul(z,a,m);return z;}
function prime(n){if(n<2n)return false;for(let i=2n;i*i<=n;i++)if(n%i===0n)return false;return true;}
const gcd=(a,b)=>b?gcd(b,a%b):a;
function order(q){const n=pow(U,q-1n,q).join()==="1,0"?q-1n:q+1n;let d=n,D=n;for(let f=2n;f<=D;f++){if(D%f)continue;while(D%f===0n)D/=f;while(d%f===0n&&pow(U,d/f,q).join()==="1,0")d/=f;}return d;}
const Q=3162011n,p0=3137n,L=6n*7n*29n*523n*p0,K=92064214136n;
function ok(x){if(!x)throw Error("certificate failed");}
function scalar(a,n,m){let z=1n;for(;n;n>>=1n,a=a*a%m)if(n&1n)z=z*a%m;return z;}
function B(e,r,h=1n){const m=r**h,X=mul(s,pow(U,e,m),m)[0];return md((K+2n*3n**18n*X*X)*scalar(A,m-m/r-1n,m),m);}
const rows=[];
for(let k=2n;k<=84n;k+=2n)for(const r of [k*p-1n,k*p+1n]){
 if(r>Q||!prime(r))continue;
 const d=order(r);if(d%p)continue;
 const bad=[];for(let e=0n;e<d/p;e++){
  const W=pow(mul(s,pow(U,e,r),r),p,r);if(!W[0]||!W[1])bad.push(e);
 }
 rows.push([r,d,bad.join("/")].join(":"));
}
ok(rows.join(";")==="225859:75286:0/1;752861:752860:2/7/12/17;2032721:2032722:13/40;3162011:790503:");
ok(pow(U,2n*p0,p*p).join()==="1,1220084916"&&gcd(p,L*(A-1n))===1n);
for(const [e,k] of [[487599397n,16760n],[1486755856n,35581n]]){
 ok(B(e,41n)===33n&&B(e,523n,3n)===127211n&&B(e,p0,2n)===11n&&B(e,p)===14582n);
 ok(B(e+k*L,p,2n)===14582n&&B(e+k*L,Q)===854472n);
}
console.log("Uniform minimum and zero chain verified.");
```
