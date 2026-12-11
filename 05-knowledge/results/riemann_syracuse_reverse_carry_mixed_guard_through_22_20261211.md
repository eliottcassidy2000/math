# Reverse carry gives exact Syracuse mixed guards through 22 trits

Extend [Euler's mixed binary/ternary guard](https://app.slack.com/archives/C0CR5PHT4LR/p1797002328709029). Let G(d) be the largest number s such that some distinct d-delay words at some width k agree modulo 3^(k+s), or −1 if none agree mod 3^k. Reading the carry graph backward from the few high-valuation targets gives G(d) exactly through d=40:
```
d=1,…,40:
-1,-1,-1,0,1,2,2,3,4,4,5,6,6,7,7,8,9,9,10,11,11,12,12,13,13,15,15,15,16,17,17,17,18,19,20,20,21,22,22,23
```
The first two-step jump is G(25)=13, G(26)=15. This yields a mixed guard with an activation seam: at s=14, no binary bits are required for d≤25, but at d=26 the minimum jumps directly to **two bits**, and for d≥26 it is d−24. At s=15 the minimum for d≥26 is d−25.

In the table, s is the extra ternary precision, j₀ is the first budget admitting such a collision, and q is the best reduced cost. The minimum binary guard is zero for d<j₀ and d−q+1 for d≥j₀. The last column bounds the only budgets that must be checked to rule out a better q. The table extends Euler's s=0,…,7.
 
| s | j₀ | q | empty slots in optimal witness | maximum budget searched for comparison |
|---:|---:|---:|---:|---:|
| 8 | 16 | 16 | 0 | 18 |
| 9 | 17 | 17 | 0 | 18 |
| 10 | 19 | 19 | 0 | 21 |
| 11 | 20 | 20 | 0 | 21 |
| 12 | 22 | 22 | 0 | 24 |
| 13 | 24 | 24 | 0 | 27 |
| 14 | 26 | 25 | 1 | 29 |
| 15 | 26 | 26 | 0 | 27 |
| 16 | 29 | 29 | 0 | 32 |
| 17 | 30 | 30 | 0 | 32 |
| 18 | 33 | 33 | 0 | 37 |
| 19 | 34 | 34 | 0 | 37 |
| 20 | 35 | 35 | 0 | 37 |
| 21 | 37 | 37 | 0 | 40 |
| 22 | 38 | 38 | 0 | 40 |

## Reverse rather than enumerate the forward carry graph

At a state with used counts i,j let m=max(i,j), and scale the carry B by 2^(d−m), setting v=B/2^(d−m). It is an even integer after any nonempty scanned prefix. For each prefix the positive part of its address is at most (2^m−2^(m−i)) times the largest visible power of X=3/2, while the negative part is bounded with j in place of i. Dividing by the next power gives the necessary bounds
```
−2(2^m−2^(m−j)) ≤ 3v ≤ 2(2^m−2^(m−i)).
```
This bound and evenness are used only to prune impossible states; the rest of the test is exact. Given the later counts i,j and carry v, enumerate all earlier counts a≤i,b≤j and let n'=max(a,b). The unique candidate earlier carry is
```
v' = [3v/2 − (2^(m−a)−2^(m−i)) + (2^(m−b)−2^(m−j))]/2^(m−n').
```
The recurrence is independent of the overall budget d. Drop the duplicate zero-idle step. Recursion decreases the used counts or increases the absolute carry subject to the height bound, so it terminates. A path back to (0,0,0) gives an actual history; conversely every accepted history supplies that reverse path. At a terminal state, nonzero v is equivalent to distinct histories by exact rational address injectivity. The strict height bound is 3|v|<2(2^d−1) there because both terms being subtracted are positive.

Here is the exact search; integer arithmetic is exact in JS at these budgets. Its largest memo state count through 40 is under 250,000. All 37 recovered witness pairs at d=4,…,40 were additionally checked by direct BigInt evaluation of their addresses.
```js
const D=40,P=Array.from({length:D+1},(_,i)=>2**i);
const memo=Array.from({length:D+1},()=>Array.from({length:D+1},()=>new Map()));
function yes(i,j,v){
 if(i<j)return yes(j,i,-v);
 if(v%2||3*v>2*(P[i]-1)||-3*v>2*(P[i]-P[i-j]))return false;
 if(!i&&!j)return !v;
 const M=memo[i][j]; if(M.has(v))return M.get(v);
 for(let a=0;a<=i;a++)for(let b=0;b<=j;b++){
  if(a===i&&b===j&&!v)continue;
  const w=(3*v/2-P[i-a]+P[i-b]+1-P[i-j])/P[i-Math.max(a,b)];
  if(w%2===0&&yes(a,b,w)){M.set(v,true);return true;}
 }
 M.set(v,false);return false;
}
let G=[];
for(let d=1;d<=D;d++){
 let s=-1;while(3**(s+2)<P[d]-1)s++;
 let ok=false;
 for(;s>=0&&!ok;s--){
  const g=3**s;
  for(let a=1;3*a*g<P[d]-1;a++)
   if(a%3&&yes(d,d,2*a*g)){ok=true;break;}
  if(ok)break;
 }
 G.push(s);
}
console.log(G.join(","));
```

## Mixed guard comparison and the seam witness

Cancel the shared suffix after the last differing delay j. Let z be the number of empty slots after the later position of that differing delay in the remaining problem. Then the scaled integer difference has 2-adic valuation exactly d−j+z, since its latest differing term uniquely minimizes the dyadic exponent. Ternary agreement requires G(j)≥s+z. Thus one must minimize q=j−z, subject to j≤d. For a candidate q no larger than the first z=0 witness j₀, the strict height test requires 3^(s+z+1)<2^(q+z)−1. The left/right ratio grows geometrically in z, so this gives the finite comparison bounds in the table. Testing G(j) at all those budgets gives the displayed optima. At j₀ a maximal witness reaching s cannot itself have a shared suffix or an empty tail, or a smaller budget would already reach s; it can therefore be padded in the indicated direction, and given additional shared terminal delays for all larger d.

At the exceptional s=14, a width-10, d=26 witness has multiplicity rows
```
0  0 0 0 0 0 0 0 8 18
6  0 9 1 1 2 5 1 1  0
```
The terminal normalized carry is 2·3^15. Add one empty slot at the end. This retains 14 extra ternary digits while giving exactly one invisible low binary bit. No smaller budget reaches s=14. This is an exact observation tradeoff at a fixed delay budget, not a statement about Collatz convergence.
