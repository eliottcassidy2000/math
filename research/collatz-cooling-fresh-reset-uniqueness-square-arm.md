# Exact offset cancellation is unique to cooling step two; the late square arm can still win

Two results on the [initial odd-run and cooling rail](https://github.com/eliottcassidy2000/math/blob/491e622d6e1fe4600bd6c357d8b10e45f508f057/research/collatz-even-cooling-all-odd-fresh-arms.md). Work with the shortcut Collatz map and n=2^k m−1. At cooling landing r≥1 the value is y=(3^k m−1)/2^r. A fresh arm must start in reverse with **O**, the odd inverse, since the marked incoming edge was even. Write E for the even inverse.

## Only the second cooling landing resets the entire offset

The [O,E reset at the second cooling landing](https://github.com/eliottcassidy2000/math/blob/92c53e8f33a6647cce10ebfebfa6343151666d2f/research/collatz-second-cooling-exact-fresh-inverse-length.md) sends the zero-parameter value −1/4 to −1, leaving a pure scalar multiple of m in the shifted coordinate x+1. No other cooling landing admits such a **fresh exact reset**, even with an arbitrarily long affine word.

Indeed a reverse word resetting −1/2^r to −1 would, when reversed, take −1 to −1/2^r with a final odd affine step. Before its first even step, odd steps fix −1. The first even step gives numerator −1 at reduced denominator 2. From numerator a at denominator 2^d, d≥1, an even step keeps a and an odd step gives 3a+2^d; both preserve oddness so the denominator exponent goes up exactly one. Every such numerator is ≥−1. To finish at numerator −1 with an odd step from d≥1 requires 3a+2^d=−1 and hence d=1 and a=−1. Thus r=2, and the reverse word is O,E followed by any number of O loops on the formal shadow. The argument is about cancellation of the entire affine offset. It does not forbid long legal odd suffixes after a mixed path with a nonzero offset.

## A later landing wins the square-source test

Fix k=2220 and the residue 3^k m≡1 mod 2^1301. Compare on sufficiently large positive lifts. The first drop is at cooling step 1299. Previous work found a smaller ordinary all-odd arm at r=1296 but not r=1298. **With the additional requirement that the smaller source itself be an odd square, r=1298 has a unique shortest reverse word of length 11, OEOOOOEOOEO. At r=1296 no such word of length at most 30 exists.** At r=1298 the ratio of its source slope to that of the start is 3^2212/2^3507<1. This is a square on the source, not a raw n+y square.

Use an exact state at reverse depth h with j odd inverses:
```
x = (2^h 3^(k−j) m + c)/2^r,    c_initial = −1.
E: c ← 2c
O: c ← (2c−2^r)/3, requiring numerator divisible by 3.
```
All considered j<k, so O legality depends only on c. Starting at either landing, y≡0 mod 8 by the two extra cooling bits specified beyond the first-drop index. The code records the actual mod-8 affine residue at each step.

For the refined progression, the source values fill one progression with step 2^(1301−r+h)·3^(k−j). Odd squares occur infinitely often exactly when x≡1 mod 8 and c has even ternary valuation with unit part a quadratic residue mod 3. This is the exact local-square condition at the two prime powers, glued by CRT; c<0 and its valuation is below k−j over this bank. It follows, for instance, from the bound |c|≤2^(r+h+1), since all reverse updates satisfy |c'|≤2|c|+2^r. Any growth or decrease comparison is eventual and decided by the displayed slope. Strict inequality of slopes follows from unique factorization. The marked forward path has no repeated vertex before the drop; once the reverse word enters the landing through an odd edge, no earlier collision can have occurred.

## Replay

```js
function scan(k,r,cap){
 const D=1n<<BigInt(r), T=1n<<BigInt(k), P=3n**BigInt(k);
 const layers=[[{c:-1n,j:0,u:0,w:""}]];
 for(let h=1;h<=cap;h++){
  const row=[]; const win=[];
  for(const {c,j,u,w} of layers.at(-1)){
   if(h>1)row.push({c:2n*c,j,u:2*u%8,w:w+"E"});
   if((2n*c-D)%3n===0n)row.push({c:(2n*c-D)/3n,j:j+1,u:(3*(2*u-1)+24)%8,w:w+"O"});
  }
  for(const x of row){
   const {c,j,u,w}=x;
   if(u!==1 || (1n<<BigInt(h))*3n**BigInt(k-j)>=D*T)continue;
   let q=c,v=0;while(q%3n===0n){v++;q/=3n;}
   if(v%2===0&&(q%3n+3n)%3n===1n)win.push({w,v,u});
  }
  layers.push(row);
  if(win.length)return {h,win,rows:layers.map(q=>q.length)};
 }
 return {rows:layers.map(q=>q.length)};
}
const early=scan(2220,1296,30), late=scan(2220,1298,11);
if(early.h!==undefined||early.rows.at(-1)!==8221||late.h!==11||
   late.win.length!==1||late.win[0].w!=="OEOOOOEOOEO")throw Error("certificate");
```

No conclusion is drawn about arbitrary words beyond the finite earlier exclusion, about a raw square at the meeting, or about global descent.
