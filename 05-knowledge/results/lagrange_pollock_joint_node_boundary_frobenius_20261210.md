# Pollock boundary points and node tangents: a joint splitting law

The [cubic boundary census](https://github.com/eliottcassidy2000/math/commit/2e865d3a892df52e9e9672588beabc176114c97e) and the [tangent census for one mixed pair](https://github.com/eliottcassidy2000/math/commit/a947b84fef99689473d44bea1f9c3147f12a22af) are not independent over all primes. They become independent **after conditioning on \(p\bmod3\)**. The three noncube tangent laws are still correlated with one another: when all twelve nodes are rational and \(p\equiv1\bmod3\), an even number of the three pairs has nonsplit tangents.

In particular, exactly \(1/1728\) of rational primes have all boundary points rational for all six pairs of distinct shapes \(T,O,I,U\) (where \(U\) is the cube), and all twelve nodes with split tangents for \(TO,TI,OI\). The first such prime is \(98041\) by finite replay. Over a quadratic extension the proportion rises to \(35/108\). These are geometric splitting frequencies across primes, not frequencies of singular primes at an individual integer target.

## 1. The common two-primary field

Let \(A_j\) be the leading coefficient and \(r_j\) a chosen derivative root for the shapes \(T,O,I\), respectively. Write
\[
 t_j=A_jr_j,\qquad
 (t_T,t_O,t_I)=\left(\frac{\sqrt3}{18},\frac{\sqrt{-6}}9,\frac{\sqrt{-5}}6\right).
\]
A node of the pair \(ij\) has tangent square class \(\pm z_{ij}\), where \(z_{ij}=-t_i t_j\); the sign switches when exactly one of its critical inputs switches. These formulas refer to primes outside \(2,3,5,29\), so the four mixed nodal parameters per pair are distinct. Set
\[
 K=\mathbb Q(i,\sqrt3,\sqrt{-6},\sqrt{-5}),\qquad
 L=K(\sqrt{z_{TO}},\sqrt{z_{TI}},\sqrt{z_{OI}}).
\]
The four rational square classes generating \(K\) are independent: the valuations at \(2,5\) first isolate the corresponding classes, then the valuation at 3 and the sign finish. Thus \([K:\mathbb Q]=16\).

The relation
\[
 z_{TO}z_{TI}z_{OI}=-(t_T t_O t_I)^2
\]
makes their product a square in \(K\). This is the only square-class relation. Any nonempty proper product of the \(z_{ij}\) contains some \(t_j\) an odd number of times. Use the involution of \(K\) that negates just this radical and fixes \(i\). It sends that product \(w\) to \(-w\). If \(\beta^2=w\) in \(K\), it would send \(\beta\) to \(\pm i\beta\), so its square would send \(\beta\) to \(-\beta\), a contradiction. Therefore \([L:K]=4\), and \(L/\mathbb Q\) is Galois: conjugates of each added square root are among its two signs and their multiples by \(i\). Its degree is 64.

## 2. Exact base-field tangent census

Put \(\epsilon_3=\chi_p(-3)\), so \(\epsilon_3=+1\) exactly for \(p\equiv1\bmod3\), and put \(d_T=\chi_p(3)\), \(d_O=\chi_p(-6)\), \(d_I=\chi_p(-5)\) in this section. The triple \((d_T,d_O,d_I)\) is uniform even given \(\epsilon_3\), and the sign of \(-1\) is then \(\epsilon_3 d_T\). A pair has four rational nodes exactly when both its derivative signs are positive. Otherwise it has none.

Conditioned on a visible pair and \(\chi_p(-1)=-1\), exactly two of its nodes split. When \(\chi_p(-1)=1\), the four nodes of any visible pair share one sign. If only one pair is visible, its sign is a fair bit: the four lifts of the Frobenius action on \(K\) differ by the kernel \(\operatorname{Gal}(L/K)\), which can toggle any selected pair. If all three pairs are visible and \(\chi_p(-1)=1\), the Frobenius is trivial on \(K\); the possible signs are uniformly the four vectors with product \(+1\).

This gives the complete conditional law:

| Visible pairs | Probability in either congruence class | \(p\equiv1\bmod3\) | \(p\equiv2\bmod3\) |
|---|---:|---|---|
| None | \(1/2\) | none | none |
| \(TO\) alone | \(1/8\) | 0 or 4 split, equally | 2 split |
| \(TI\) alone | \(1/8\) | 0 or 4 split, equally | 2 split |
| \(OI\) alone | \(1/8\) | 2 split | 0 or 4 split, equally |
| All three | \(1/8\) | all split or exactly one pair all split, four equal patterns | 2 split per pair |

The two singleton-pair columns differ because \(OI\) alone requires \(d_T=-1\), unlike \(TO\) and \(TI\).

## 3. Joining the two-primary and three-primary fields

The full cubic boundary field is
\[
 N=\mathbb Q(\zeta_3,\sqrt[3]4,\sqrt[3]{15},\sqrt[3]6),
\]
with group \(\mathbb F_3^3\rtimes C_2\) of order 54. The intersection \(N\cap L\) has degree dividing both 54 and 64, hence at most two. It contains \(\mathbb Q(\sqrt{-3})\), so this is exactly the intersection. The compositum group is the fiber product over that shared quadratic character, of order \(1728\). The fibers of its projections over either fixed character are Cartesian products. By [Chebotarev](https://kskedlaya.org/cft/sec_zeta.html), any splitting statistics read separately from \(N\) and \(L\) are therefore independent conditioned on that character. This is a prime census, not a claim that events for different visible node pairs themselves are independent.

For the six boundaries, over \(\mathbb F_{p^f}\), every point is rational as follows. At \(p\equiv2\bmod3\) the boundary Frobenius is a reflection of order two, so this happens exactly when \(f\) is even. At \(p\equiv1\bmod3\) its translation is zero with conditional probability \(1/27\); every translation is killed when \(3\mid f\). For all twelve node tangents, odd \(f\) preserves the base-field census: the conditional probability of every tangent splitting is \(1/32\) for \(p\equiv1\bmod3\) and zero for \(p\equiv2\bmod3\).

If \(f=2\bmod4\), all nodes are present. The quadratic norm test from the single-pair census says pair \(ij\) is nonsplit precisely when \(\chi_p(-1)=1\) and \(d_i\ne d_j\). In particular the nonsplit pairs form a cut of the triangle, of size 0 or 2. Given either congruence class, all tangents split with probability \(5/8\): if \(\chi_p(-1)=-1\) (probability \(1/2\)), all split; otherwise the other two derivative signs must both agree with \(d_T\) (probability \(1/8\) including the sign constraint). If \(4\mid f\), every tangent splits.

Combining gives the exact density of simultaneous full splitting:

| \(\gcd(f,12)\) | Density |
|---:|---:|
| 1 | \(1/1728\) |
| 2 | \(35/108\) |
| 3 | \(1/64\) |
| 4 | \(14/27\) |
| 6 | \(5/8\) |
| 12 | \(1\) |

At \(f=1\) this also just says that the prime splits completely in \(NL\). Both degrees are needed: the boundary rule alone gives \(1/54\), and the node rule alone gives \(1/64\), but multiplying those **unconditional** probabilities would miss a factor of two.

The [tame min–max calculation](https://github.com/eliottcassidy2000/math/commit/fef651810f9f6694c7be38e1cef71812ff7b8632) was a useful reminder that two marginals can each be correct while their joint law is constrained. Here the common quadratic character is the obstruction to taking a product; the within-tangent parity is a second, separate constraint.

## Replay

First enumerate the base modes below \(10^4\). Then search for the first simultaneously split prime; scaling all \(t_j\) by 18 does not change any of the three tangent square classes.

```js
const mod=(x,p)=>(x%p+p)%p;
const primes=[], rows=[3,-6,-5], edges=[[0,1],[0,2],[1,2]];
const counts={}, four={}, perfect=[];
for(let p=2;p<10000;p++){
 if(primes.some(q=>q*q<=p&&p%q===0))continue;
 primes.push(p);if([2,3,5,29].includes(p))continue;
 const sq=new Map(), cube=new Map();
 for(let x=0;x<p;x++){
  const s=x*x%p,c=s*x%p;
  if(!sq.has(s))sq.set(s,x);
  cube.set(c,(cube.get(c)||0)+1);
 }
 const roots=rows.map(r=>sq.get(mod(r,p)));
 const tilde=roots.map((x,j)=>x===undefined?undefined:x*[1,2,1][j]);
 // t_T = sqrt(3)/18, t_O = sqrt(-6)/9, t_I = sqrt(-5)/6.
 // Scaling all t_i by 18 gives (sqrt(3),2sqrt(-6),3sqrt(-5)).
 tilde[2]=roots[2]===undefined?undefined:3*roots[2];
 const bits=edges.map(([i,j])=>{
  if(tilde[i]===undefined||tilde[j]===undefined)return "-";
  if(p%4===3)return "2";
  return sq.has(mod(-tilde[i]*tilde[j],p))?"4":"0";
 });
 const b=[2,15,30].map(d=>cube.get(d%p)||0);
 if(p%3===2&&b.some(r=>r!==1))throw p;
 const active=bits.filter(s=>s!=="-");
 if(![0,1,3].includes(active.length))throw ["active",p,bits];
 if(active.length===3){
  if(p%3===2&&active.some(s=>s!=="2"))throw ["odd",p,bits];
  if(p%3===1&&(active.includes("2")||active.filter(s=>s==="0").length%2))throw ["parity",p,bits];
 }
 const key=[p%3,bits.join("")].join(":");counts[key]=(counts[key]||0)+1;
 if(p%3===1){
  const n=[4,15,6,30,12,20].filter(d=>(cube.get(d%p)||0)===3).length;
  four[n]=(four[n]||0)+1;
  if(n===6&&bits.join("")==="444")perfect.push(p);
 }
}
console.log({counts,four,perfect});
const N=100000,sieve=new Uint8Array(N+1);
for(let p=2;p*p<=N;p++)if(!sieve[p])for(let j=p*p;j<=N;j+=p)sieve[j]=1;
function pw(a,x,p){let b=1;while(x){if(x&1)b=b*a%p;a=a*a%p;x>>=1;}return b;}
const isSq=(a,p)=>pw(mod(a,p),(p-1)/2,p)===1;
const root=(a,p)=>{for(let x=1;x<p;x++)if(x*x%p===mod(a,p))return x;throw p;};
let first;
for(let p=7;p<=N;p++)if(!sieve[p]&&p%12===1&&[4,15,6].every(a=>pw(a,(p-1)/3,p)===1)&&[3,-6,-5].every(a=>isSq(a,p))){
 const [x,y,z]=[3,-6,-5].map(a=>root(a,p));
 if(isSq(-2*x*y,p)&&isSq(-3*x*z,p)&&isSq(-6*y*z,p)){first=p;break;}
}
if(first!==98041)throw first;
console.log({first});
```
