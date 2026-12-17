# Collatz: a rational loop beats repeated 110 at 24 reverse steps

Use the positive shortcut map. On a dyadic cylinder forcing a sufficiently long repeated growing parity word (every nonempty prefix has slope greater than 1), count seed addresses that admit a positive smaller source joining during the forced ascent via a different incoming edge. The reverse budget is independent of the forward time. Densities below are conditional on the dyadic cylinder, over the same **unshifted seed** residue modulo the indicated power of 3. They count the eventual lifting behavior, not accidental bounded-seed exceptions.

| Reverse budget | Denominator | Repeated 110 | Repeated 11011011010 |
|---:|---:|---:|---:|
| 20 | 129140163 | 24131115 | 24131115 |
| 21 | 387420489 | 73353438 | 73353438 |
| 22 | 1162261467 | 220066875 | 220066875 |
| 23 | 3486784401 | 675247185 | 675247185 |
| 24 | 10460353203 | 2029452894 | 2042824212 |
| 25 | 31381059609 | 6088358682 | 6128472636 |

At budget 24 the **only new receipt after the common first eight forward steps** lands at forward step 15 and uses the reverse tape `001100001110111101111111`. It gives the source (512n+423)/729, exactly when n≡180 mod 729 on the marked dyadic cylinder. Unioning that cylinder with the old set adds 13,371,318 of 3^21 addresses; the whole cylinder must not simply be added to the old count. The repeated 110 set is a subset at budgets 24 and 25 (on the common ternary coordinate, **not** the dyadic coordinate). The new receipt also witnesses that relative to the two differing dyadic cylinders, identical seed trits are not sufficient to predict all short joins without the forward tape.

Example: n=11,033,595 has the required first 15 parities and reaches 19,882,901 in 15 steps; the smaller source 7,749,247 reaches it in 24 steps. The two traces have no earlier common vertex, and no height on the marked path before the landing drops below n. This example needs only the 15-step dyadic prefix; it does not claim to lie on the longer forced repetition used to count stabilized density.

## The square-source test removes the entire gain

Write n=180+729t. The new source is exactly 127+512t, hence 7 mod 8 for **every** compatible lift. It is never a square. As a separate check, reading three additional prescribed parity bits at each landing determines the landing mod 8; the inverse tape transports that residue since 3 is invertible mod 8. Require the resulting source to have residue 0, 1, or 4. The two words then have identical address sets at budgets 23, 24, and 25, respectively counting 59,295,402 of 3^19, 180,482,418 of 3^20, and 543,996,810 of 3^21. This counts a necessary square condition only; it does not establish actual square representatives.

## Exact compiler

Write the forward landing as (a n+b)/d, with a=3^s and d a power of 2. A reverse word of length l with h odd inversions gives numerator A n+C over D, where A=2^l a, C=2^l b+d c and D=d 3^h. Update c to 2c for an even inverse, and 2c−3^h for an odd inverse. The first inverse has parity opposite the actual incoming edge. The marked dyadic class already supplies all binary divisibility. A branch is impossible unless 3^min(h,s) divides C; otherwise it gives one seed residue mod 3^max(h−s,0). Integrality propagates back to each inverse step by multiplying by powers of 2, which are units at 3. For sufficiently large n the source is positive and is smaller exactly when A<D, or A=D and C<0. All full-prefix slopes on these two loops exceed 1; the forward landing precedes the first drop provided n is large enough. Within either finite branch, distinct times have distinct slopes (a nonempty coefficient is never 1), so for sufficiently large n there are no internal repeats. A prior intersection with the marked pre-landing path would then force the same incoming edge, contrary to freshness.

For a reverse cap L, no further landing can help once the block-boundary slope exceeds (3/2)^L: later blocks only grow the boundary slope and their internal slopes relative to it exceed 1. In each DFS the most aggressive possible remaining slope contraction is (2/3) per step, so the pruning is safe. Count the union in a least-significant-trit trie; compare tries only on the shared unshifted seed address. For the original 110 compiler the normalization was B=n+5; the count is preserved by translation but *individual* residues are not. The result is not coverage for every seed or a proof of Collatz.

## Sources and next test

The [repeated-110 census](https://github.com/eliottcassidy2000/math/blob/579adf7831961c72850b4ac77a6e62d8ba79b0d7/research/collatz-repeated-110-fresh-join-ternary-coverage.md) used the integer fixed point. The [rational-loop construction](https://github.com/eliottcassidy2000/math/blob/db6ee2de8d276d38a24d8efd3fa18b351ca0f37f/research/collatz-rational-parity-loops-and-ordered-many-arm-first-joins.md) gave the comparison block, with fixed point −3767/139. The old [stable-shadow floor](https://github.com/eliottcassidy2000/math/blob/a0fd52b8f3a23db292c383d41d673a1db241ecc2/research/collatz-ascent-all-phase-stable-shadow-coefficient-floors.md) cannot be applied to the rational fixed point without a new shadow argument; the replay instead keeps the numerator exactly. The [Gilbreath first-hit inversion card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fold-right-edge-preimages-and-addressed-bit-audits.md) supplies the distinction between meeting and crossing. Tao's [first passage and 3-adic mixing proof](https://www.cambridge.org/core/journals/forum-of-mathematics-pi/article/almost-all-orbits-of-the-collatz-map-attain-almost-bounded-values/1008CC2DF91AF87F66D190C5E01C907F), sections 1.3 and 3–5, controls a distribution after transporting to a lower scale, not deterministic coverage of a fixed address. Here both address and no-prior-drop promise remain marked. A useful next test is whether a different rational block improves the count even after the mod-8 square condition, before spending ternary reads on an actual square-source test.

## Exact replay (JavaScript)

```js

function square8(w,j,tape){
 let p="";for(let i=j;i<j+3;i++)p+=w[i%w.length];
 let v;
 for(let z=0;z<8;z++){
  let x=z,s="";for(let i=0;i<3;i++){s+=x%2;x=x%2?(3*x+1)/2:x/2;}
  if(s===p){v=z;break;}
 }
 for(const t of tape)v=t==="0"?2*v%8:(3*(2*v-1)+24)%8;
 return [0,1,4].includes(v);
}
function census(w,L,first=false,gate=false){
const pow=(a,k)=>a**BigInt(k),mod=(a,m)=>(a%m+m)%m, inv=(a,m)=>{let b=m,x=1n,y=0n;while(b){let q=a/b;[a,b]=[b,a%b];[x,y]=[y,x-q*y]}return mod(x,m)};
const P=Array.from({length:L+1},(_,j)=>pow(3n,j));
let a=1n,b=0n,d=1n,s=0, j=0,root={},depth=0;
function add(r,h){let t=root;depth=Math.max(depth,h);for(let i=0;i<h&&!t.hit;i++){let k=Number(r%3n);r/=3n;t=t[k]??={}}t.hit=true;}
while(!j || (j%w.length!==0 || (!first && a*pow(2n,L)<d*P[L]))){
let bit=Number(w[j%w.length]);j++;if(bit){a*=3n;b=3n*b+d;s++;}d*=2n;
function dfs(l,h,c,tape){
 const A=a<<BigInt(l), C=(b<<BigInt(l))+d*c, D=d*P[h];
 if(C%P[Math.min(h,s)])return;
 if(A*pow(2n,L-l)>D*P[L-l])return;
 if((A<D || A===D&&C<0n) && (!gate||square8(w,j,tape))){let n=Math.max(0,h-s);let r=n?mod(-(C/P[s])*inv(A/P[s],P[n]),P[n]):0n;add(r,n);}
 if(l<L){dfs(l+1,h,2n*c,tape+'0');dfs(l+1,h+1,2n*c-P[h],tape+'1');}
}
if(bit)dfs(1,0,0n,'0');else dfs(1,1,-1n,'1');
}
function sum(t,h){if(!t)return 0n;if(t.hit)return P[depth-h];return sum(t[0],h+1)+sum(t[1],h+1)+sum(t[2],h+1);}
return {w,L,first,j,depth,count:String(sum(root,0)),den:String(P[depth]),ratio:Number(sum(root,0))/Number(P[depth]),root};
}
for(const L of [20,21,22,23,24,25])
 console.log(["110","11011011010"].map(w=>{const {root,...r}=census(w,L);return r;}));
function intersect(a,b,k,d){
 if(!a||!b)return 0n;
 if(a.hit&&b.hit)return 3n**BigInt(d-k);
 return [0,1,2].reduce((s,i)=>s+intersect(a.hit?a:a[i],b.hit?b:b[i],k+1,d),0n);
}
for(const L of [24,25]){
 const a=census("110",L),b=census("11011011010",L);
 if(intersect(a.root,b.root,0,a.depth)!==BigInt(a.count))throw Error("not nested");
}
for(const L of [23,24,25]){
 const a=census("110",L,false,true),b=census("11011011010",L,false,true);
 if(a.depth!==b.depth||a.count!==b.count||intersect(a.root,b.root,0,a.depth)!==BigInt(a.count))throw Error("gated sets differ");
 console.log("mod8 square gate",L,a.count,a.den);
}
const T=x=>x%2n?(3n*x+1n)/2n:x/2n;
const trace=(x,h)=>{const a=[x];while(h--)a.push(x=T(x));return a};
const a=trace(11033595n,15),b=trace(7749247n,24);
if(a.at(-1)!==19882901n||a.at(-1)!==b.at(-1)||
 a.slice(0,-1).some(x=>b.includes(x)||x<a[0]))throw Error("bad witness");
```
