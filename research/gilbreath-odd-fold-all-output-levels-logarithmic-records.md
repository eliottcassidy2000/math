# Every odd boundary output has an exact logarithmic-size record certificate

Extend the [largest missed input and exact cooling defect](https://github.com/eliottcassidy2000/math/blob/5ce825e16a42c8ebb5c01b125cf7f7e90072942c/research/gilbreath-odd-fold-exact-cooling-defect-and-largest-hole.md), which finds the highest failing input (its output is 3). Here one backwards scan gives the highest input for *each* odd output level and a sharp bound on the number of distinct records needed.

Let c_i be arbitrary nonnegative even controls for h↦|h−c_i|, let S=Σc_i and let T_i=Σ_{j>i}c_j. For any odd y≥3, find the **rightmost** index i with
```
c_i − T_i − 1 ≥ y.
```
If none exists, no positive odd input ≤S+1 has output y. Otherwise the largest such input is exactly
```
h_max(y) = S − 2T_i − y.
```
In particular the maximum output on the budget interval is max(1,max_i(c_i−T_i−1)). Every odd level between 1 and that maximum occurs. The first statement recovers the earlier highest-hole result by taking y=3.

**Backward proof.** For a suffix of mass T, every odd argument above T+1 is in its subtraction tail; the one there mapping to y is T+y. Suppose the suffix has no preimage for y inside its budget interval. Prepending c creates a preimage exactly if the reflected branch can reach T+y, i.e. c−1≥T+y, in which case the new input is c−T−y. If instead there is already a preimage H inside the suffix budget, its largest such value lifts to c+H, and no input on the reflected branch, which is less than c, competes with it. This proves the formula. The image of a consecutive interval of odd integers under an even absolute fold is again a consecutive interval of odd integers. Since S+1 always maps to 1, there are no omitted intervening output levels.

## Sharp compression with bounded controls

Scan right to left and save an index only when q_i=c_i−T_i−1 reaches a **strict new maximum** above 1. A query y≥3 uses the first saved record with q_i≥y. Its stored tail charge T_i supplies the highest preimage exactly. This is a complete certificate for highest preimages, not a list of all members of every fiber.

If controls are at most B, then the number of records is at most
```
max(0, floor(log₂((B+2)/3))).
```
Indeed the first saved control is at least 4. If an earlier record i surpasses the later record j then c_i>c_j+T_i−T_j≥2c_j. By evenness this requires c_i≥2c_j+2. Hence record r requires a control at least 3·2^r−2. The reverse-ordered controls 4,10,22,46,... attain the bound: the record thresholds are 3,5,7,9,... in that scan. For instance with B=14, at most two records suffice no matter how long the packet is.

This compression gives exact information for an abstract odd-boundary packet, not a method for placing that packet on the genuine prime-2 wall. In the [cap-14 template census](https://github.com/eliottcassidy2000/math/blob/0add310729fbf744ce4db8cd522a7a61bc05f847/research/prime-run-cap-fourteen-exact-left-boundary-cooling-budget.md), no record survives for any of the 66 templates. The [named return-rail algorithm](https://github.com/eliottcassidy2000/math/blob/047c4d27a3e64034b64129b78e39b217e028579a/research/rh-witt-rails-growing-cutoff-optimal-recourse.md) provides a different example in which it is enough to retain the first address that can change a decision.

## Finite independent check
```javascript
let checks=0;
for(let n=0;n<=5;n++){
 function visit(c){
  if(c.length<n){
   for(let a=0;a<=10;a+=2) visit([...c,a]);return;
  }
  const S=c.reduce((s,x)=>s+x,0), H={};
  for(let h=1;h<=S+1;h+=2)H[c.reduce((a,b)=>Math.abs(a-b),h)]=h;
  for(let y=3;y<=11;y+=2){
   let T=0,m=0;
   for(let i=c.length-1;i>=0;i--){
    if(c[i]>=T+y+1){m=S-2*T-y;break;}
    T+=c[i];
   }
   if((H[y]??0)!==m)throw Error([c,y,m,H]);
  }
  checks++;
 }
 visit([]);
}
if(checks!==9331)throw Error(checks);
```
