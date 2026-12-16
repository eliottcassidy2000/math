# Petersen face pools with both cut faults and individual faults

In the [fixed Petersen face model](https://github.com/eliottcassidy2000/math/blob/e0869b388d0c16142cfa790e0663074b0bb99629/research/petersen-face-pools-all-fixed-fault-budgets.md#if-complements-count-as-separate-reports), there are 31 nonzero forms on the five-dimensional binary syndrome space. Each may be queried twice, using complementary face subsets. The thirty rival syndromes are every nonzero one except the all-six vector (u).

Add two separate kinds of faults per hypothesis: **s cut faults** (each flips all queried representatives of one form, whether there are one or two) and **t individual report faults**. Counts are adversarial, not probabilities. Write (q=2s+t). For **s+t at least 8**, the exact fixed minimum is:

| Effective budget q | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 or more |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| Reports | 35 | 38 | 42 | 45 | 51 | 54 | 58 | 61 | impossible |

For example, four cut faults plus four individual faults need 51 reports; seven cut faults plus one individual fault need 61. With only cut faults, complements give no additional protection for a fixed bank: the once-only table applies. The remaining intermediate two-budget region is not classified here.

## Exact mixed-error test on any fixed bank

For a rival syndrome, let (j) be the number of distinct queried forms that distinguish it from zero, and (k) the number of those forms queried twice. The two truth words differ in (j+k) physical coordinates. When testing whether their error balls meet, the cut faults from both worlds can cancel the differences on at most (2s) forms, choosing the doubled ones first. The exact remaining distance is
[
D_s(j,k)=\max(0,j+k-2s-\min(k,2s)).
]
If this is at most (2t), partition the chosen form flips between the two worlds, at most (s) each; then partition the remaining individual differences, at most (t) each. This constructs an identical received transcript. Conversely the union of the cut flips cannot remove more differing coordinates than this deletion rule, and individual faults cannot remove more than (2t). The bank works precisely if (D_s(j,k)>2t) for all thirty rivals.

For each rival (j\le16), the number of forms taking value one. If (2s\ge j), a cut adversary can cancel every distinction. Otherwise if (k<2s), the residual is (j-2s\le16-2s\le2t) for (s+t\ge8). Therefore a valid bank must always have (k\ge2s), and the test reduces to (j+k\ge2q+1). Conversely, distance (2q+1) is always sufficient even without this restriction: at most (2q) differing bits can be erased between the two hypotheses. Thus in this regime the exact independent-report table at budget (q) transfers unchanged.

## Why an additional shortening is needed at twelve independent faults

For distance (d=2q+1\ge17), a rank-four bank cannot suffice: its kernel must be the untested line, and each rival gives at most sixteen ones among the doubled rank-four forms. Some read is therefore one on (u). Restrict the input to that form's zero hyperplane, a dimension-four space in which every nonzero input is tested. This drops one output and gives the lower bound (1+G_4(d)), where (G_4(d)=d+\lceil d/2\rceil+\lceil d/4\rceil+\lceil d/8\rceil) is the [dimension-four distance bound](https://github.com/eliottcassidy2000/math/blob/e0869b388d0c16142cfa790e0663074b0bb99629/research/petersen-face-pools-all-fixed-fault-budgets.md).

At (d\ge25), some form that is one on (u) must itself occur twice: otherwise for every tested rival the forms vanishing on (u) contribute at most 16 ones and the other forms at most 8. Indeed a rival is linearly independent of (u), so each of the two classes of forms has exactly eight taking value one on that rival. Now restricting to that doubled form's zero hyperplane drops **both** outputs. The true lower bound is (2+G_4(d)) at (d\ge25). This explains the additional unit beyond the single-coordinate shortening bound; the numbers in the independent-report table stay unchanged.

For (q=8,\ldots,15), the attaining bank uses one copy of all 31 forms and a second representative of each form in the original distinct bank at budget (q-8). A full first bank adds sixteen to each rival's distance. The replay verifies its length, two-copy inventory and mixed-fault guarantee for all indicated budgets. No adaptive, literal-edge, or convergence claim is made.

```js

const parity=x=>{let p=0;for(;x;x&=x-1)p^=1;return p};
const range=n=>Array.from({length:n},(_,i)=>i+1);
const omit=(n,F)=>range(n).filter(x=>!F.includes(x));
const small=[[1,2,4,8],[1,2,4,8,7,11,13],omit(15,[1,2,3,4]),omit(15,[1])].map(b=>b.map(x=>x|16*parity(x)));
const distinct=[...small,omit(31,[1,2,3,4,5,6,7,8,16,24,9]),omit(31,[1,2,3,4,5,6,7,8]),omit(31,[1,2,3,4]),omit(31,[1])];
const fullq=range(15).map(x=>x|16*parity(x));
const bank=q=>q<4?small[q]:q<8?fullq.concat(small[q-4]):range(31).concat(distinct[q-8]);
function residual(B,w,s){
 let j=0,k=0; const multiplicity=new Map();
 for(const b of B)if(parity(b&w))multiplicity.set(b,(multiplicity.get(b)??0)+1);
 for(const m of multiplicity.values()){j++; if(m===2)k++; if(m>2)throw Error("pool reused");}
 return Math.max(0,j+k-2*s-Math.min(k,2*s));
}
for(let s=0;s<=7;s++)for(let t=0;2*s+t<=15;t++)if(s+t>=8){
 const q=2*s+t,d=2*q+1,B=bank(q);
 const g=d+Math.ceil(d/2)+Math.ceil(d/4)+Math.ceil(d/8)+(q>=12?2:1);
 if(B.length!==g||range(30).some(w=>residual(B,w,s)<=2*t))throw Error([s,t]);
}

```
