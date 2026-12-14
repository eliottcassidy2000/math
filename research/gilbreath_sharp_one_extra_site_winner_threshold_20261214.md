# One extra site is the sharp universal-subset threshold for Gilbreath winners

This sharpens the [per-cell witnesses](https://github.com/eliottcassidy2000/math/commit/8666861efb2896176180489fe90dcf709011d31f) and uses the [atlas distinction between tagged prime patches and subset control](https://github.com/eliottcassidy2000/abstract-structures/commit/e9510ef7a04afadcadca306b384ef0eec304f2b8).

**Theorem.** Let m≥3 and let P≥m+1 real sites be strictly increasing. For each ordered m-subset take its m−1 consecutive positive gaps, then recursively take absolute differences, marking each comparison R, L, or T according to which parent is higher (T denotes a tie). If all m-subsets give exactly the same marks, every mark is R or every mark is L. The threshold P=m+1 is optimal.

## Proof

Restrict to the first m+1 sites p_0<…<p_m. For i=0,…,m−4 the consecutive triple p_(i+1), p_(i+2), p_(i+3) can occupy either of two consecutive comparison positions by deleting the first or last pool site. Thus the entire common first comparison row has a single mark (automatic if m=3). Each consecutive pool triple also appears as a consecutive triple of an m-subset, so if this common mark were T, all original gaps would be equal. But deleting the second site in the first four shows the triple p_0,p_2,p_3, which instead has a left win. Reverse and negate the pool for the L case; it suffices to handle R. Then the original gaps are strictly increasing.

Suppose all comparison rows before a target mark have already been shown to be R on every subset. Let j be the last *site index* in the target's source interval, with positions numbered from zero. Use the following two m-subsets:

    (p_0,…,p_(j−1), p_j,     p_(j+2),…,p_m)
    (p_0,…,p_(j−1), p_(j+1), p_(j+2),…,p_m).

On the first one the target's left parent is at most B=p_(j−1)−p_(j−2): its cone lies in the preceding gaps, every such gap is ≤B, and absolute differencing never increases the maximum of nonnegative entries. Its right parent is nonnegative. Now move the single site p_j to p_(j+1). The target's left parent stays fixed. The last gap in the right-parent cone increases by p_(j+1)−p_j>B. This increases the right parent by **exactly the same amount**: at each lower comparison on the right edge of this cone, the common mark is R, so the right input is taken with coefficient +1 and the other input has not changed. The following gap, if present, changes outside the cone and is irrelevant. Hence the target in the second subset is strictly R. The common-mask hypothesis makes the target R everywhere. Induct over rows.

At P=m, there is only one m-subset. If m≥4, start with the four sites (0,1,5,11), giving gaps (1,4,6) and next row (3,2); both R and L occur, and arbitrary appended sites do not affect these marks. If m=3, the equally spaced triple gives a tie. This proves optimality. To see that the pure alternatives are nonvacuous, for any pool size start with consecutive gaps of growth factor >m+1; in any compressed set each new gap is bigger than m times every earlier gap (the geometric sum bound), which suffices for every right parent to stay larger through its at most m−3 previous folds. Reflect for L.

## What transfers, and what does not

Induction replaces a large new terminal gap by a **single-site shift with signed gain +1**. The mechanism resembles a marked arithmetic circuit: the downstream gate bits have already been verified, so a change in one boundary input propagates through a unique path with no attenuation. Without those earlier winner marks, absolute value gives a Lipschitz bound but the gain can change sign. For example the three gaps (1,4,6) compared with (1,4,7) have terminal heights 1 and 0 respectively. Thus the proof does not prescribe mixed winner patterns among actual consecutive primes and does not solve Gilbreath.

Finite control: enumerated all 335,880 words of m consecutive positive integral gaps in {1,…,6} for m=3,…,7, i.e. pools of m+1 sites. Only 14 pass the common-mark test, 7 of each direction. Also checked the explicit mixed prefix through m=20.

```js
function marks(p){let a=p.slice(1).map((v,j)=>v-p[j]),s="";while(a.length>1){a=a.slice(1).map((v,j)=>{s+=Math.sign(v-a[j])+1;return Math.abs(v-a[j]);});}return s;}
let tested=0,uniform=0,R=0,L=0;const a=[];
function rec(n){if(a.length===n){let p=[0];for(const g of a)p.push(p.at(-1)+g);const s=marks(p.slice(1));if(p.every((_,j)=>marks(p.filter((_,i)=>i!==j))===s)){uniform++;if(/[^2]/.test(s)&&/[^0]/.test(s))throw Error("nonconstant");if(s[0]==="2")R++;else L++;}tested++;return;}for(let x=1;x<=6;x++){a.push(x);rec(n);a.pop();}}
for(let m=3;m<=7;m++)rec(m);
for(let m=4;m<=20;m++){let p=[0,1,5,11];while(p.length<m)p.push(p.at(-1)+p.length+5);const s=marks(p);if(!s.includes("0")||!s.includes("2"))throw Error("sharp");}
console.log({tested,uniform,R,L});
```
