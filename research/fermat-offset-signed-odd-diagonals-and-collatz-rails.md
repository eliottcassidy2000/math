# Fermat offsets: signed odd diagonals and the marked Collatz rails

**Result.** For every Fermat rung n≥8, the earlier-Fermat bank, the dyadic square test and the separate odd-prime-power tests on both neighbors exclude every positive offset below **12,392**, improving the **8,672** uniform fence of the [Farey-edge certificate](https://github.com/eliottcassidy2000/math/blob/ece52dd8c238062f08b988af5fc8d2e3277ce0da/05-knowledge/results/fermat_farey_edges_and_berggren_leg_fence_20261209.md). For odd offsets the first survivors of these tests are **110,465** on h≡1 mod 32 and **47,135** on h≡−1 mod 32. These are survival thresholds, not alternate orientations.

## 1. Preserve key, sign and precision

Set S=2^s, M=S², s≥3, and P(h)=2Mh−h²+1. For h>1 and odd p^k dividing h−ε (ε=±1), P(h)≡2εS² mod p^k. The square read is the **signed diagonal fiber** x²=2ε in the multiplication table mod p^k. In the [signed eighth wedge](https://github.com/eliottcassidy2000/math/blob/57d67e95a184de2238725c2a5723f09770bb82b6/05-knowledge/results/paired_tilings_multiplication_wedge_20261209/README.md), x and −x fold to one diagonal mark; the output sign must remain. There is exactly one folded root on each passing prime-power sheet (two opposite roots before folding), by simple-root lifting. The local count table for p=1,3,5,7 mod 8 is (+,+),(−,+),(−,−),(+,−), ordered as (+2,−2). Over a composite odd neighbor with r distinct prime divisors the global folded root count is 2^(r−1) if all the sheets pass, zero otherwise. Folding independent signs at each sheet before assembling would discard relative sign choices; a single Jacobi sign would discard the conjunction itself. At h=16, both Jacobi checks pass, but the +2 diagonal is missing mod both 3 and 5 on h−1=15.

At odd p^k exactly dividing h, P(h)−1=h(2S²−h) has valuation k; it is the sign of b mod p that chooses the lift. This relies on S being a unit at the odd primes in question (automatic here). The two neighbor tests remove 0,1,2,1 residues at p=1,3,5,7 mod 8, respectively. On any fixed dyadic phase h=a+2^j m, the deleted counts stay exactly the same as a function of m, since 2 is a unit at every odd prime. The dimension-one interval upper-bound sieve can thus be used in the *length of the phase* (number of m's, not original interval length), uniformly in the dyadic phase and the Fermat rung. Neither a CRT table nor this upper bound ensures an integer square.

## 2. The phase sharpening

If h is even, P(h) must be 1 mod 8, so 4|h; the h≡4 mod 8 phase makes the positive odd number h−1 equal 3 mod 8, impossible because products of 1 and 7 mod 8 remain 1 or 7. Thus 8|h.

If h>1 is odd, write h=ε+2^t u with ε=±1 chosen by h mod 4 and u odd, t≥2. For t≤2s−3, v₂(P(h))=t+1 and the odd unit of P(h) equals −εu−2^(t−1)u² mod 8. A square requires t odd. At t=3 this forces u≡3ε mod 8, but t=3 alone already puts (h+1)/2 in class 5 if ε=+1, or (h−1)/2 in class 3 if ε=−1. The respective odd prime-factor tests prohibit those phases. Therefore t≥5 (the range t>2s−3 already implies t≥4, and t=4 at s=3 has odd square valuation, since t<2s). For all t≤2s−3 the surviving dyadic shells on the odd side are exactly
\[
 t\ge5,\quad t\text{ odd},\qquad h\equiv\varepsilon(1-2^t)\pmod{2^{t+3}},
\]
as a test of 2-adic squareness after deleting t=3. The odd-neighbor tests may still remove members of those shells. This is a nested precision law, not an eight-step periodic orbit.

## 3. What the two Collatz formulas actually read

With T(x)=(3x+1)/2^{v₂(3x+1)} on positive odd inputs, put y_+=6h+1 and y_−=6h−1. Their shortest permissible odd predecessors are respectively x_+=8h+1 (valuation two) and x_−=4h−1 (valuation one): 3x_++1=4y_+, 3x_−+1=2y_−. The formulas h=(y_+−1)/6 and h=(y_−+1)/6 are marked address inverses, within y≡±1 mod 6. The user's y≡1 and y≡7 mod 8 phases are exactly 4|h in these respective rails, and the square sieve improves them to y≡±1 mod 48. At odd surviving h≡1 mod 32 the pair (y_+,y_−) is (7,5) mod 8, and at h≡−1 mod 32 it is (3,1). Reducing y mod 8 alone therefore cannot tell which signed /6 formula applies to a general target.

This follows the [marked Bott–Collatz atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fermat-bott-clock/README.md) and the [stable marked-matrix comparison](https://github.com/eliottcassidy2000/math/blob/ece52dd8c238062f08b988af5fc8d2e3277ce0da/05-knowledge/results/collatz_bott_marked_periodicity_20261007d.md): preserve the coordinate, not just its unmarked class. The common finite sign character table here is the character table of (Z/8)×, with (2/p), (−2/p), and their product (−1/p). [Bott's Theorem II](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/bott4.pdf) and [Atiyah–Bott–Shapiro §4](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/abs.pdf) concern genuine stabilization, not a mod-8 reindexing of this arithmetic. The comparison is the information one must keep through the change of representation.

## 4. Exact finite replay

For rung n≥8, M=2^(2^(n−1)), so M=1 mod every prime in P below: their product is 2^128−1. The bank checks 2−(h−1)^2. For 2≤h≤2,000,000, the dyadic square criterion is exactly that for 1−h² since v₂(1−h²)≤22 and 2S²h is divisible by 2^129. At h=1, P(1)=2S² is not a square. The replay uses all prime divisors of the neighbors, not a bounded-neighbor-prime window.

| Phase | First survivor | Survivors through 2,000,000 |
|---|---:|---:|
| even | 12,392 | 151 |
| odd, h≡1 mod 32 | 110,465 | 9 |
| odd, h≡−1 mod 32 | 47,135 | 10 |

The earlier-Fermat bank plus the dyadic test, without the two separately factored neighbors, first passes at 8,672. Surviving these particular tests does not give an integral chord or a second orientation. The remaining problem from the Farey-edge proof is still to find the interior edge, not merely several compatible local reads.

```js
function run(){
const B=2000000;
const lp=new Int32Array(B+2); for(let p=2;p<lp.length;p++)if(!lp[p])for(let j=p;j<lp.length;j+=p)if(!lp[j])lp[j]=p;
function allowed(x, signs){while(x>1){const p=lp[x];if(p!==2&&!signs.includes(p%8))return false;x/=p;}return true;}
function v2(x){let k=0;while(x%2===0){x/=2;k++;}return [k,x];}
const mod=(a,p)=>(a%p+p)%p;
function pow(a,n,p){let r=1n;for(;n;n>>=1n,a=a*a%p)if(n&1n)r=r*a%p;return r;}
const P=[3n,5n,17n,257n,65537n,641n,6700417n,274177n,67280421310721n];
const prime=p=>{if(p===2n)return true;if(p<2n||p%2n===0n)return false;for(let d=3n;d*d<=p;d+=2n)if(p%d===0n)return false;return true;};
if(!P.every(prime)||P.reduce((a,p)=>a*p,1n)!==(1n<<128n)-1n) throw Error("Earlier-Fermat prime bank");
const small=P.slice(0,7).map(p=>{const q=Number(p);if(q>70000)return null;const s=new Uint8Array(q);for(let j=0;j<q;j++)s[j*j%q]=1;return s;});
function earlier(h,j){const p=P[j],z=mod(BigInt(h)-1n,p),f=mod(2n-z*z,p);return small[j]?small[j][Number(f)]===1:f===0n||pow(f,(p-1n)/2n,p)===1n;}
let first=[null,null,null],count=[0,0,0],firstOld=null;
for(let h=1;h<=B;h++){
  if(h===1)continue; // 2S^2 has odd valuation
  const [a,u]=v2(h-1),[b,v]=v2(h+1);
  const dy=(a+b)%2===0&&mod(-u*v,8)===1;
  if(!dy)continue;
  let bank=P.every((_,j)=>earlier(h,j));
  if(bank&&firstOld===null) firstOld=h;
  if(!bank||!allowed(h-1,[1,7])||!allowed(h+1,[1,3]))continue;
  const k=h%2===0?0:(h%32===1?1:2);
  if(first[k]===null)first[k]=h;
  count[k]++;
}
return {B,firstOld,first,count};
}
const actual=run();
if(JSON.stringify(actual)!==JSON.stringify({
  B:2000000,firstOld:8672,first:[12392,110465,47135],count:[151,9,10]
}))throw Error(JSON.stringify(actual));
console.log(actual);
```
