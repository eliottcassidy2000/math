# The next unfolded Pell relay after 37643

Fix a branch e modulo 6 and a coarse B address at 37643. By the [37643 read](https://github.com/eliottcassidy2000/math/blob/c638d088bbcbffd57ebcdaf360f512a7f09197e5/research/collatz-pell-37643-relays-first-3137-digit-without-reflection-fold.md), this fixes e modulo 18822=lcm(6,6274). The original 37643 return is regular and both coordinates are units: at the 37643 orbit a zero coordinate would be a fixed address of the conjugation-with-sign ambiguity, which is excluded by the unfolded coset test there. Its first finer digit is therefore affine of unit slope in the next exponent digit mod 37643.

**3162011** is the first relay that works uniformly with just those coarse conditions. The first three primes whose actual unit orders even contain the required factor all fold. Their tables are:
```
relay prime    unit order     size h after the coarse step    (bar(v)/v)^h
225859            75286            37643                      +1
752861           752860           376430                      +1
2032721         2032722           338787                      −1
3162011          790503           263501                      (2051664,3138524)
```
Both branches have the stated return tests. For a subgroup H of order h in the norm-one torus over the new field, two orbit elements with the same squared X-coordinate differ by a common sign or by signed conjugation. A sign changes the exponent by h/2 if available; that is zero modulo the odd digit size 37643. Signed conjugation occurs iff bar(v)/v is in ±H. Then the reflection acts by j→c−j, which genuinely folds the target digit. If h is odd, membership in ±H is precisely the condition that its hth power is +1 or −1; if h is even the condition is +1. These criteria also hold for split quadratic algebras, whose norm-one group is cyclic. Thus the higher prime's squared coordinate recovers the digit modulo 37643.

This minimality uses the specified coarse view, not arbitrary extra starting marks. Requiring compatibility with the original witness guards preserves sufficiency of 3162011. A failure on the larger coarse orbit by itself would not prove failure on every smaller additionally marked orbit.

At the successful prime there are **seven** distinct new addresses per lift digit before keeping the old e mod 7 mark: h=7·37643 and h is odd, so the squared-coordinate map is injective on the full coarse orbit. The old 41 board supplies e mod 7. Since 18822 is a unit mod 7, fixing that mark makes the address and the first 37643 digit a bijection. Thus a relay can read its target exactly while reporting one extra phase. This does not by itself distinguish the Pell branches or add a Collatz descent condition.

```js


const mod=(x,p)=>(x%p+p)%p;
const mul=(a,b,p)=>[mod(a[0]*b[0]+6n*a[1]*b[1],p),mod(a[0]*b[1]+a[1]*b[0],p)];
const unit=[5n,2n],seed=[6n,1n],N=1396758314638357n;
function pw(n,p){let b=unit,a=[1n,0n];for(;n;n>>=1n,b=mul(b,b,p))if(n&1n)a=mul(a,b,p);return a;}
function pow(a,n,p){let b=1n;for(;n;n>>=1n,a=a*a%p)if(n&1n)b=b*a%p;return b;}
function inv(a,p){return pow(mod(a,p),p-2n,p);}


const q=37643n,T=18822n;const gcd=(a,b)=>b?gcd(b,a%b):a;
function isp(p){if(p%2n===0n)return p===2n;for(let d=3n;d*d<=p;d+=2n)if(p%d===0n)return false;return p>1n;}
const seedInv=30n;let valid=[],range=0n;
search: for(let k=2n;k<=84n;k+=2n)for(const f of [-1n,1n]){
 const p=k*q+f;if(!isp(p))continue;
 let ord=pow(6n,(p-1n)/2n,p)===1n?p-1n:p+1n;
 if(ord%q)continue;let n=ord;
 for(let d=2n;d*d<=n;d++)if(n%d===0n){while(n%d===0n)n/=d;while(ord%d===0n&&pw(ord/d,p).join()==="1,0")ord/=d;}
 if(n>1n)while(ord%n===0n&&pw(ord/n,p).join()==="1,0")ord/=n;
 if(ord%q)continue;
 const v=gcd(T,ord), H=ord/v;
 const rows=[];for(const a of [1n,4n]){let x=mul(seed,pw(a,p),p);x=[x[0],mod(-x[1],p)];let y=mul(x,x,p).map(c=>mod(c*inv(30n,p),p));
 let b=[1n,0n];for(let n=H;n;n>>=1n,y=mul(y,y,p))if(n&1n)b=mul(b,y,p);
 rows.push(b.join());}
 let ok=rows.every(a=>a!=="1,0"&&(H%2n===0n||a!==(p-1n)+",0")); valid.push([p,ord,H,rows]);if(ok)break search;
}
if(String(valid.map(row=>row[0]))!=="225859,752861,2032721,3162011")throw Error("candidate list");
if(String(valid.map(row=>row[1]))!=="75286,752860,2032722,790503")throw Error("orders");
const expect=["1,0","1,0","2032720,0","2051664,3138524"];
for(let i=0;i<4;i++)if(valid[i][3].some(x=>x!==expect[i]))throw Error("fold");
if(valid[3][2]!==7n*37643n)throw Error("extra phase");

```
