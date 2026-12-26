# Equal-slope predescent joins do occur: a 37-shortcut infinite positive ray

The [primitive-head collision at odd-depth 24](https://github.com/eliottcassidy2000/each-problem/commit/209800cec6473b9a3f90fb0b2068c238eb6242c2) is also a counterexample to universal exclusion of genuine equal-slope ascent joins. This is a physical forward witness, not just a residue collision. It does **not** prove an equality-only maximum-slope obstruction or contradict the finite depth-32 exclusion.

Let T(n)=(3n+1)/2 for odd n and n/2 for even n. For every integer k>=0 take
```
m = 79,911,321,595 + 274,877,906,944 k
n = 79,911,321,599 + 274,877,906,944 k
```
with difference four. Both are odd, and their first 37 shortcut parity words are respectively
```
1101101101101101110100110110101101101
1111111111111111100000111111000000100
```
Both have exactly 24 odd steps and are strictly ballot: at every nonempty prefix of length j, 3^a>2^j. Therefore every point in each prefix is greater than its own positive starting point (the affine carry is nonnegative). The common endpoint at depth 37 is
```
164,213,397,650 + 564,859,072,962 k.
```
No earlier point in one of these two prefixes equals any point in the other (even at different times). At the common endpoint the final parities of the two words differ, so this is the first join, not a suffix artifact. The raw ordinary map has the same endpoint after 37+24=61 ordinary steps in each arm; the shortcut-to-raw relation does not imply an earlier raw join.

## Why the primitive head transfers

The reverse exponents e_1,...,e_h of an inverse head give cost E=sum e_i and inversion x=(2^E X-A)/3^h, where A=sum_{j=1}^h 3^(j-1) 2^(E-S_j), S_j=sum_{i<=j}e_i. At debt zero, a primitive first strict crossing has E=floor(h log_2 3) and S_j>j log_2 3 for j<h. Read the exponents in reverse order as a forward odd step followed by e_i-1 even steps. The completed forward blocks before the end have cost E-S_j<(h-j)log_2 3, so every completed block is strictly ballot. Within each block the odd step is first and the subsequent even steps monotonically reduce its slope to the already-safe block-end slope. Consequently the entire forward word is ballot. Positivity plus the congruence ensures a literal trajectory, not an abstract word.

In the cited h=24,E=38 example the two reverse exponent lists are
```
2,2,1,2,1,2,2,1,2,1,3,2,1,1,2,1,2,1,2,1,2,1,2,1
4,7,1,1,1,1,1,6,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1
```
with carries A1=1437408533605, A2=307690387681 and A1-A2=4*3^24. At X=82106698825 the two inverse starts are m,n above. The first exponents are 2 and 4, so both forward paths share at least one terminal even step, inverted by doubling X. Removing their common last even step gives exactly the shorter 37-step witness; X itself is their common step-38 output. Both have final multiplier 3^24/2^37. Starting shifts by 2^38 preserve the full dyadic parity cylinder, giving the infinite ray. Shifts with X becoming even need not preserve the accelerated odd-endpoint interpretation; they do preserve all 37 shortcut parities.

## Exact verification of the whole ray

The following checks the literal base prefixes and all 38*38 affine intersection equations for nonnegative integral k. Only (37,37) agrees, identically. Thus the claim about first joint is uniform over the ray, not extrapolation from a finite scan.

```js
const m=79911321595n,n=79911321599n,D=2n**38n;
const W=["1101101101101101110100110110101101101","1111111111111111100000111111000000100"];
function affine(x,w){
 let a=x,b=D,h=0,ret=[[a,b]];
 for(let j=0;j<w.length;j++){
  const bit=BigInt(w[j]);
  if(a%2n!==bit||b%2n)throw Error("parity");
  if(bit){a=(3n*a+1n)/2n;b=3n*b/2n;h++}else{a/=2n;b/=2n}
  if(3n**BigInt(h)<=2n**BigInt(j+1)||a<x||b<D)throw Error("not ballot");
  ret.push([a,b]);
 }
 if(h!==24)throw Error("odd count");return ret;
}
const A=affine(m,W[0]),B=affine(n,W[1]),sol=[];
for(let i=0;i<=37;i++)for(let j=0;j<=37;j++){
 const c=B[j][0]-A[i][0],d=A[i][1]-B[j][1];
 if(!d&&!c)sol.push([i,j,"all"]);else if(d&&c%d===0n&&c/d>=0n)sol.push([i,j,String(c/d)]);
}
if(JSON.stringify(sol)!==JSON.stringify([[37,37,"all"]]))throw Error("earlier intersection");
if(A[37][0]!==164213397650n||A[37][1]!==564859072962n)throw Error("landing");
```

The [first-crossing receipt compiler](https://github.com/eliottcassidy2000/math/commit/deaa43d18c56f1ed81dea168f2df9724d97fca6d) and [ordinary/shortcut first-join transport atlas](https://github.com/eliottcassidy2000/math/commit/1334c31105d370a5d207c9a628f7b98aff4705d8) separate a symbolic lane, a literal ancestor, and ordinary raw intermediates. Here the reverse head supplies the lane and ballot positivity supplies the actual forward witness.

**Remaining distinction.** The larger seed at k=0 even has a time-zero smaller odd ancestor, 53,274,214,399, reaching it in one shortcut. Thus this is not a strict-rival blind pair. It refutes all-depth equal-slope *join exclusion*, but not the assertion that equality-only joins are redundant once all strict rivals are admitted. That stronger maximum-slope question remains open. The minimal possible physical equal-slope depth is not established here; the present witness is at 37.


## Stronger follow-up: the entire ray has a strict dominating witness

At the common step-37 site Y=2X, there is a shorter strict rival from
```
r=60,751,179,687 + 208,971,104,256 k.
```
Its 16-shortcut parity word to Y is 1110110101101101 with 11 odd steps. In particular r<m by 19,160,141,908+65,906,802,688 k. This follows from the exact inverse exponents (2,2,1,2,1,2,2,1,2,1,1) to X at cost 17, removing the terminal even step to Y. The slope 3^11/2^16 strictly exceeds the tied slope 3^24/2^37, since cross multiplication gives difference 5,837,596,187,885,568>0. The exponent list requires only the fixed first eleven ternary digits of X, so the same path survives every k>=0. It is also a literal ballot ascent (check each prefix), so it is a strict dominating predescent witness, not an inverse parity artifact. Therefore the entire infinite ray is **never** an equality-only obstruction at its tied endpoint. This separates the two all-depth questions definitively for this family.

Exact replay:
```js
let r=60751179687n,d=208971104256n,h=0,w="1110110101101101";
for(let j=0;j<w.length;j++){
 const p=BigInt(w[j]); if(r%2n!==p||d%2n)throw Error("parity");
 if(p){r=(3n*r+1n)/2n;d=3n*d/2n;h++}else{r/=2n;d/=2n}
 if(3n**BigInt(h)<=2n**BigInt(j+1))throw Error("ballot");
}
if(r!==164213397650n||d!==564859072962n||h!==11)throw Error("endpoint");
```
