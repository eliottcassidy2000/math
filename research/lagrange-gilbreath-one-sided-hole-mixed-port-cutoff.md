# Exact mixed-port budget for one-sided hole menus

**PROVED:** threshold decomposition for the minimum number (or additive cost) of named middles. **FINITE-EXACT:** three minimal-range examples where mixing low and high beats every high-only bank. Independent input menus only, not prime adjacency.

Let A=[0,D]∩Z minus nonempty H⊆[1,t], with D≥3t. Read the two differences (|a−b|,|b−c|) from independent a,b,c∈A. [Parmenides](https://github.com/eliottcassidy2000/abstract-structures/blob/ee276d627d856745266ece7b8ce50bf305b88986/abstract-concepts/gilbreath-one-sided-holes-named-port-budget.md) shows the output is a full square with 0,D forced as old middles. [Weil](https://github.com/eliottcassidy2000/math/blob/273891ccbbf492fded61f356ff63dcfc3b119b73/research/weil-gilbreath-one-sided-hole-exact-three-port-difference-test.md) gives an exact third-port criterion and notes that the first uncovered column is the controlling one. Here is the resulting optimization for all bank sizes and a sharp small example where low ports are indispensable to the optimum.

The endpoints leave only the cells (h,D−k) for h,k∈H and their transposes. Any other useful port must realize some D−k, so it is either a surviving low u∈[1,t] or a high D−u with u∈[1,t]. They have distinct rectangles on the uncovered H×H board.
- High port D−u covers **all rows** in precisely the columns k≥u for which k−u∈A. Every short distance h is possible: use D−u+h if h≤u, or D−u−h>t otherwise.
- Low port u covers the columns k≥u without another restriction: u+D−k is in the intact upper interval there. Its rows are the h with u+h∈A or u−h∈A (the latter includes 0).

For a set D₀ of desired columns, let C(D₀) be the exact high-only covering cost. For m∈H let R(m) be the exact cost of covering all short rows H by low row-sets with u≤m. Use infinity if one shore cannot be covered. Then the additional cost beyond the forced endpoints is exactly

    min( C(H), min_(m in H) [ C(H ∩ [1,m−1]) + R(m) ] ).

The lower bound comes from taking the least column not covered by the chosen highs. The low ports usable there must already cover all rows; the same ports also cover every later column. The upper bound simply combines the independent optimal high and low banks for a chosen m: the high part covers the earlier columns and the low part covers all remaining ones, even when the high part happens also to cover m. This argument works with nonnegative individual additive costs as well. It turns a two-dimensional covering problem into one-dimensional subproblems with a named threshold, not a claim that either 1D set cover is greedy.

## First strict mixed example

For t=9 and H={1,3,6,7,8,9}, the bank {0,D,5,D−1} has four total middles. High port D−1 covers columns 1,3,6. Low port 5 covers all rows and every column k≥5. Since the hole differences include 1 and the first hole is 1, Weil's theorem excludes three total.

Every high-only solution needs at least three additional ports. Column 1 forces shift 1. The remaining columns 7,8,9 cannot all be handled by one high shift: at shifts 1,…,7, at least one k−u is a hole; shifts ≥8 cannot reach 7. Shifts 1,2,4 do cover all columns. Thus five total high-only versus four mixed. Exhausting the original two-dimensional board directly finds no earlier strict case through t=8; t=9 has three, the other two being {2,4,6,7,8,9} and {3,4,6,7,8,9}. For t=10 the original 246 three-port cases remain, but eight menus benefit from allowing mixed banks beyond that threshold.

This is the same accounting distinction as the [partial-rebuild wheel cut](https://github.com/eliottcassidy2000/math/blob/ab53dabc07a640513d8407e8e7d0274febcf315d/research/littlewood-gilbreath-semantic-cut-rewire-nine-states.md): solving the right coverage problem matters even when one fresh state would forget all of the named-port cost. The low portfolio here is not a rewire and retains actual midpoint values. There is no lower global prime-wheel cutoff.

## Exact replay (JavaScript function body)

```js
function solve(t,h){
 const H=Array.from({length:t},(_,i)=>i+1).filter(x=>(h>>(x-1))&1), Is=k=>k>=0&&!(k<=t&&k>0&&(h>>(k-1)&1));
 const C=Array.from({length:t},(_,u)=>h&~(h<<(u+1))&~((1<<u)-1));
 const R=Array.from({length:t},(_,p)=>{const u=p+1;return Is(u)?H.reduce((v,k)=>Is(u+k)||Is(u-k)?v|(1<<(k-1)):v,0):0;});
 function opt(M,S){const seen=new Map([[0,0]]);function f(x){if(seen.has(x))return seen.get(x);const b=x&-x;
 let k=100;for(let j=0;j<S.length;j++)if(S[j]&b)k=Math.min(k,1+f(x&~S[j]));seen.set(x,k);return k;}
 const s=f(M);let x=M,U=[];if(s<100)while(x){const j=S.findIndex(q=>(q&x)&&f(x&~q)===f(x)-1);U.push(j+1);x&=~S[j];}return [s,U];}
 const all=opt(h,C);let k=all[0], opts=[];
 for(const m of H){const a=opt(h&((1<<(m-1))-1),C.slice(0,m-1)), b=opt(h,R.slice(0,m));if(a[0]+b[0]<=k){if(a[0]+b[0]<k){k=a[0]+b[0];opts=[];}opts.push([m,a,b]);}}
 return {H,t,k,all,opts};
}
let n=0; const hs=[];
for(let t=1;t<=9;t++)for(let h=1;h<1<<t;h++){
 const D=3*t,{H,k,all,opts}=solve(t,h);
 const S=new Set(Array.from({length:D+1},(_,i)=>i).filter(x=>!H.includes(x)));
 const ok=(a,b)=>S.has(a-b)||S.has(a+b);
 const pairs=H.flatMap(j=>H.map(i=>[i,D-j]));
 const cov=[...S].map(q=>pairs.reduce((a,[i,j],b)=>ok(q,i)&&ok(q,j)?a|(1n<<BigInt(b)):a,0n)).filter(Boolean);
 const target=(1n<<BigInt(pairs.length))-1n;
 const memo=new Map([[0n,0]]);
 function f(b){if(memo.has(b))return memo.get(b);const p=b&-b;let m=100;for(const q of cov)if(q&p)m=Math.min(m,1+f(b&~q));memo.set(b,m);return m;}
 if(f(target)!==k)throw Error('direct physical cover');
 if(k<all[0])hs.push([H,k,all[0]]);
 n++;
}
return {n,hs};
```
