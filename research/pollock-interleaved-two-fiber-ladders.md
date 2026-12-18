# Interleaving two sparse Pollock fibers beats using the same two blocks in succession

Start from the [fixed-moment sparse ladder](https://github.com/eliottcassidy2000/math/blob/4ac63e1366dd3526f4c17a338cfac0621a22aeb8/research/pollock-sparse-digit-gap-ladder.md). Its two reported one-block radices, 69.5 and 108, are **optimal among all chains on their respective whole fibers**, not just among chains on the reported subintervals. But fusing two differently scaled copies into one digit set improves both rates substantially:

| Slots | Scale pair | Certified chain endpoints | Maximum gap | Effective radix |
|---|---:|---:|---:|---:|
| 7+7 | 3, 7 | 1,967,280 to 2,221,360 | 21 | 254,101/21 ≈ 12,100.05 |
| 7+8 | 3, 4 | 863,346 to 948,690 | 4 | 21,337 |
| 8+8, all distinct | 3, 8 | 5,952,650 to 6,645,645, before a uniform translation | 22 | 693,017/22 ≈ 31,500.77 |

Compare the separate-block factors 69.5²=4,830.25, 69.5·108=7,506 and 108²=11,664. For the mixed row the seven-slot side need not be distinct. The displayed pairs are best in the finite bank of coprime scales from 1 through 8, independently for their three layouts. These are not claims of unrestricted optimum. A smaller exact witness for the 8+8 layout uses scales 3 and 4, endpoints 1,021,154 and 1,114,974, and gap just 3; its radix is 93,823/3.

## Why composition beats multiplying the radices

Use the centered tetrahedral value F(x)=(x³−x)/6 on positive integers (it is the ordinary tetrahedral number at index x−1, including zero). The two fibers here are sorted positive centered indices with (slot count, sum, square sum) equal to (7,91,1629), or (8,124,2730) with distinct indices. Let A and B be their full finite sets of possible tetrahedral totals. If a whole list in A is dilated by a, its total is a³A + (a³−a)S_A/6, with the last term the same for the entire fiber. Translating any such list likewise adds a constant determined by its first two moments and the translation. So composing the two operations gives, up to a uniform integer translation, the exact output set
```
a³ A + b³ B.
```
Its two moments are again independent of the two selected representations. In the all-distinct case translate the second scaled list far enough to lie entirely above the first and both entirely above 1. This produces one constant shift of the output set, not a different shift at each digit. The same can be done for the earlier seed if positivity rather than zero padding is desired.

The first block's gaps are not interval boundaries: a digit from a later fiber sum can fall *inside* them. For example with the 8+8 scales 3 and 4, a lone scale-4 bank has every gap at least 64 when measured in the fused coordinate. The joint bank has a chain 93,820 wide with maximum gap 3. A strategy that extends an *already complete interval* separately at each of the two steps cannot take advantage of that interleaving: with width W, gap g, and external integer dilation d allowed only when gd³≤L, it grows L by at most the single-chain radix 1+W/g. The two-stage bound is the product of the optimal individual radices, so the fused result is a strict separation from that strategy, not just a different way to round a scale.

## Converting the finite witness to long consecutive intervals

Use a fixed seed interval of length at least the relevant maximum gap; the original one-block construction has radix greater than one and can produce a sufficiently long seed in O(1) slots. From length L, use scale d=floor((L/g)^(1/3)) on the whole fused block. Then every next gap is at most L and length becomes L+Wd³. Relative loss against the displayed radix is O(L^(-1/3)), summable along the sequence of lengths. The first length at least M is O(M), with a fixed constant for each bank. The scales and all translations needed to separate blocks grow geometrically up to O(M^(1/3)): the maximum centered index after a stage rises by at most a fixed multiple of that stage's scale. Each stage adds a fixed number of indices, so even their **sum** is O(M^(1/3)). The bound is optimal in order since the nonnegative output range with total index sum I is O(I³). A translation beyond the previous maximum at each stage keeps the full 8+8 witness distinct. Fixed moments at every stage give fixed moments throughout each long interval.

Consequently the cost is at most 14 log_(254101/21) M+O(1), or 16 log_(693017/22) M+O(1) with distinct terms. The interval's location is controlled by the construction, not prescribed independently. This does not reduce the slot count to five or establish Pollock's conjectures.

## Exact replay

Enumerate the sorted positive lists with their remaining slot number n, sum s and square sum q. Prune if q*n<s*s, or if the minimum possible sorted-list sum exceeds s. The two enumerations visit 82,753 and 268,500 nodes with the last-slot shortcut, and yield 516 and 943 lists giving 404 and 653 distinct totals respectively. For any sorted distinct output set, the only candidate thresholds are its successive gaps. Start with components of size one and add adjacent edges in order of gap g. A component's endpoint difference divided by g is the objective to maximize. Every optimum is considered: before a new edge enters the component, increasing g with unchanged endpoints cannot improve the ratio. Intermediate components at a tied g cannot beat the full component at that g. Compare ratios by cross multiplication.

```js
function fiber(k,S,Q,D){
  let A=new Set, rows=0, nodes=0;
  function go(a,n,s,q,c){
    nodes++;
    if(q*n<s*s || s<n*a+D*n*(n-1)/2)return;
    if(n===1){if(s>=a&&s*s===q){A.add((c+s**3-S)/6);rows++;}return;}
    for(let x=a; x*n+D*n*(n-1)/2<=s && x*x<=q; x++)
      go(x+D,n-1,s-x,q-x*x,c+x**3);
  }
  go(1,k,S,Q,0);
  return {A:[...A].sort((a,b)=>a-b),rows,nodes};
}
function opt(A){
  const n=A.length, P=Int32Array.from(A,(_,i)=>i), R=Int32Array.from(P);
  const E=A.slice(1).map((v,i)=>[v-A[i],i]).sort((a,b)=>a[0]-b[0]);
  function root(i){while(i!==P[i]){P[i]=P[P[i]];i=P[i];}return i;}
  let best=[0,1,0,0];
  for(const [g,i] of E){
    const l=root(i),r=root(i+1); P[r]=l; R[l]=R[r];
    let lo=A[l], hi=A[R[l]], w=hi-lo;
    if(w*best[1]>best[0]*g)best=[w,g,lo,hi];
  }
  return best;
}
function sum(A,B,a,b){
  const x=a**3,y=b**3,lo=x*A[0]+y*B[0], hi=x*A.at(-1)+y*B.at(-1);
  const bit=new Uint8Array(hi-lo+1), out=[];
  for(const u of A)for(const v of B)bit[x*u+y*v-lo]=1;
  for(let i=0;i<bit.length;i++)if(bit[i])out.push(i+lo);
  return out;
}
const F=[fiber(7,91,1629,0),fiber(8,124,2730,1)];
const gcd=(a,b)=>b?gcd(b,a%b):a;
console.log(F.map(({A,rows,nodes})=>[A.length,rows,nodes,opt(A)]));
for(let i=0;i<2;i++)for(let j=i;j<2;j++){
  let block=[0,1], scales;
  for(let a=1;a<=8;a++)for(let b=i===j?a:1;b<=8;b++)if(gcd(a,b)===1){
    let r=opt(sum(F[i].A,F[j].A,a,b));
    if(r[0]*block[1]>block[0]*r[1]){block=r;scales=[a,b];}
  }
  console.log(i,j,scales,block);
}
```
