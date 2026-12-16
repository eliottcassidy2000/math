# Odd starts break the even-to-odd plateau for short-gap-one probes

The frozen minimum-sign four-hole shape is {a,a+1,a+z,a+z+1}, z>1. Let d≥6 be the highest virtual degree to be cancelled, r=d−4, and e=2 floor(r/2). This completes the [even-start valuation law](gilbreath-short-gap-one-all-degree-exact-dyadic-valuation.md) for this short-gap shape:

- If z is odd, already the first Newton coefficient after the count is nonintegral, for either parity of a.
- If z and a are even, the [known threshold](gilbreath-short-gap-one-all-degree-exact-dyadic-valuation.md) is v₂(z)≥3e+v₂(e!)−1.
- If z is even and a is odd, the sharp threshold is
```
v₂(z) ≥ 3e + v₂(e!) − 1 + (r mod 2).
```
  Exactly four lone-partner masks admit that threshold: 3, 6, 9, 12, with plus bits ordered from left to right. This is a criterion for a distinct frozen witness on **some sufficiently large dyadic board**, not a finite minimum-width formula.

| Requested degree | Least divisibility, even start | Least divisibility, odd start |
|---|---:|---:|
| 8 | 2¹⁴ | 2¹⁴ |
| 9 | 2¹⁴ | 2¹⁵ |
| 10 | 2²¹ | 2²¹ |
| 11 | 2²¹ | 2²² |

The odd-start nonic therefore cannot use the gap 16,384 of the [even-start onset witness](gilbreath-four-hole-nonic-exact-onset-4194304.md), at any width. The difference comes from the two adjacent hole pairs straddling the fixed pair boundaries.

## Odd-start formula

Put W=X⁸, u=W−1, and G=(1+X)(1+X+…+X⁷)/2. For z=2n≥4, translate to a=1. The four lone positions are 0,3,2n,2n+3. Write their signs ε₀,…,ε₃ with two pluses. The local jet from the original quotient is
```
c(u) = X⁴G(1−W^n)/u − (1+W)(1+W^n)/2 + L/[2(X⁴−1)],
L = ε₀ + ε₁ X¹² + W^n(ε₂ + ε₃ X¹²).
```
For masks 3 and 12 the last term folds into (1−W^n)/u with the additional factor ±(1+X⁴)(1+WX⁴)/2. For masks 6 and 9 the additional factor is ±u(1+X⁴+W)/2. Denote any of the four adjusted factors (including X⁴G) by F. The remaining two masks, 5 and 10, instead contribute ±(1+W^n)(1+X⁴+W)/2. They require n odd already at degree one (the term has first derivative ±(3+3n)/2 and the other terms are integral there). Then the term −n[u²]X⁴G has valuation −5 at degree two; the other terms have strictly higher valuation, so those masks do not lift. The two overlapping mixed pairs at z=2, a odd, have lone polynomial ±(1−X²⁰); its quotient has degree-two valuation at least −4, so the same −5 obstruction holds.

## Why the odd digit now needs its own bit

Let f_j=[u^j]F. The exact even-degree valuation and the bound at the following odd degree are
```
v₂(f_e) = 2−3e−v₂(e!),      v₂(f_(e+1)) ≥ v₂(f_e),     e≥2 even.
```
To see this, put P_j(t)=∏_(i<j)(t−8i). Over the common denominator 2·8^j·j!, the numerator for X⁴G is P_j(4)+P_j(12)+2∑_(t=5)^11 P_j(t). For even j the odd t terms sum to 4 mod 8, and the even terms do not change that residue (including j=2). Thus the numerator has valuation three. For odd j≥3 the four odd t terms sum to zero mod 32. At lengths 1 and 3 their residues in order t=5,7,9,11 are (5,7,9,11) and (5,31,1,27); every complete block of four factors multiplies those residues by (1,17,17,1) modulo 32. The even terms do not disturb the cancellation: at j=3 the t=6,10 values cancel mod 32, and for j≥5 each vanishes mod 32. The endpoint terms at 4 and 12 are divisible by 64. So the full numerator has valuation at least six. The two permitted adjustment factors have numerators divisible by 16 in the even case and by 64 in the odd case, using t divisible by four (and an extra factor 8j for the explicit u). This proves the valuations. All coefficients are integral away from 2 because binomial polynomials of p-adic integers are p-adic integers.

Let K=v₂(n), and D=3e+v₂(e!)−2. In degree e, the term −n f_e has valuation K−D. Every other product term uses binom(n,i) f_(e+1−i) for i≥2 and has strictly higher valuation: use v₂(binom(n,i))≥K−v₂(i), v₂(f_j)≥−3j−v₂(j!), and the positive margin 3(i−1)−v₂(i)−2 plus the factorial-valuation difference. The half-binomial baseline cannot cancel a valuation ≤−2, and is already integral at K=D−1. Thus K≥D is necessary and suffices through e. At degree e+1 and K=D, the term with i=2 has valuation −1 while the i=1 term is integral by the odd bound, and all i≥3 terms and the baseline are integral. There is no second half-integer to cancel it. Taking K≥D+1 makes everything integral.

For odd z=2n+1, one hole couple is a whole pair and the other straddles two pairs. The mixed couple's lone term is ±W^n(1−X¹²) for an even start and ±(1−X¹²) for an odd start. Its quotient contributes an odd quarter to the coefficient of u (modulo half-integers). The main term is G(1−W^(n+1/2))/u or X⁴G(1−W^(n+1/2))/u; its coefficient of u is integral in either case, since both constant coefficients are 8 and the linear coefficients are even integers. The touched-pair baseline contributes only a half-integer. Thus odd z fails before the quadratic test.

Finally, full-bank coefficients are integral on sufficiently large dyadic widths. Once the jet is integral, the [distinct-slot lift using neutral blocks and disjoint primitive switches](gilbreath-short-gap-one-all-degree-exact-dyadic-valuation.md) supplies a finite frozen witness at that degree, retaining the same short-gap shape. Neither direction makes a claim about realizing its signs on prime gaps.

## Direct quotient replay

This checks the original coefficient division (without the simplified F formulas) around the thresholds through e=26, including the four lone masks and the odd-z rejection.
```js
let kmax=27;
function choose(n,k){n=BigInt(n);let r=1n;for(let j=1n;j<=k;j++)r=r*(n-j+1n)/j;return r}
const U=Array.from({length:kmax+1},(_,j)=>{let f=Array(kmax+1).fill(0n);f[0]=1n;for(let q=0;q<j;q++){f=f.map((_,k)=>f.slice(0,k).reduce((s,c,l)=>s+c*choose(8,k-l),0n))}return f})
function test(x,z,e,r){
 const holes=[e,e+x,e+z,e+x+z], hs=new Set(holes);
 const lone=holes.map(i=>i^1n).filter(i=>!hs.has(i));
 const touched=[...new Set([...holes,...lone])];
 const C=Array.from({length:kmax+3},(_,k)=>touched.reduce((s,i)=>s+BigInt(1n-2n*(i%2n))*choose(4n*i,k),0n));
 const A=Array.from({length:kmax+3},(_,k)=>holes.reduce((s,i,j)=>s+BigInt([1,-1,-1,1][j])*choose(4n*i,k),0n));
 const vals=[];
 for(let m=0;m<1<<lone.length;m++){
  if(m.toString(2).replaceAll("0","").length!==lone.length/2)continue;
  const B=C.map((a,k)=>a+lone.reduce((s,i,j)=>s+BigInt((m>>j&1)*2-1)*choose(4n*i,k),0n));
  const H=A.map((a,k)=>2n*a+(k===0?0n:A[k-1]-B[k-1]));
  if(H[0]||H[1])throw Error("zero");
  const c=[];
  for(let j=0;j<=r;j++){
    let v=-H[j+2];
    for(let l=0;l<j;l++)for(let p=0;p<=Math.min(3,j-l);p++)v-=2n*choose(4,p+1)*c[l]*U[l][j-p];
    let d=8n*U[j][j];
    if(v%d)break;
    c.push(v/d);
  }
  if(c.length===r+1)vals.push([m,...c.map(String)]);
 }
 return vals
}
const q=n=>{let s=0;for(let j=n;j>1;j>>=1)s+=j>>1;return s};
let checks=0;
for(let k=2;k<=26;k+=2)for(let d=0;d<=1;d++)for(let off=-1;off<=1;off++)for(const m of [1n,3n,7n]){
 const v=3*k+q(k)-1+d+off;
 const z=m<<BigInt(v);
 const a=test(1n,z,1n,k+d).map(q=>q[0]);
 if(a.join()!==(off<0?"":"3,6,9,12"))throw Error([k,d,off,m,a]); checks++;
}
for(let e=0;e<=1;e++)for(let z=3;z<258;z+=2){if(test(1n,BigInt(z),BigInt(e),1).length)throw Error([e,z]);checks++;}
if(test(1n,2n,1n,2).length)throw Error("overlap");
console.log(checks);
```
