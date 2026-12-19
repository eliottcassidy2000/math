# Exact depth-three chain bounds from the 15-wheel

For prime half-gap cones above prime 5, an integer threshold B≥14, and k+1 marks three columns apart which first exceed B at depth three, the exact mod-15 wheel ceiling is a finite-state recurrence. It improves [Euler's mod-3 chain bound](./gilbreath-shift-three-prime-wheel-improves-chain-bound.md), even with no upper bound on unmarked gaps. The phrase “exact wheel ceiling” means attainable on positive-gap templates missing the zero residues modulo 3 and 5, **not** necessarily prime-admissible at all other primes or realized by consecutive primes.

First, the mod-3 restriction alone can be made uniform: **two adjacent tight seams are never possible**, for any B. Both seams return their starting prime residue mod 3. Their first half-gaps are a,a−1, and the first half-gap at the *terminal marked site* is a−2. These three gaps are taken from the same starting residue, so their following prime offsets would exhaust the three residues. Counting the terminal marked gap matters even when the terminal seam is the last one. Thus k+floor(k/2)≤B−1 in all residues of B.

## All integer seams, not just the tight ones

For consecutive marked anchors a,d put D=a−d>0. Let the two intervening half-gaps be b,c, and write P=|b−a|, Q=|c−b|, U=|P−Q|. The [shift-three inequality](./gilbreath-shift-three-threshold-chain-sharp.md) implies b>d and P+D≥B+1+U. In fact b>a: if b≤a then b−d≤D≤B−1. Hence b=a+P and P≤B. The case c=b−Q is impossible. In that case write s=P−Q, so c=a+s, |s|=U≤D−1, and the depth-two neighbor is |P−D−2s|. Both signed choices are strictly below B+1+|s|: after subtracting |s|, the positive choice is ≤P−D+|s|≤B−1, and the negative choice is ≤D+|s|−P≤2D−B−1≤B−3. Therefore c=b+Q and the neighboring depth-two value is P+D. Conversely this branch works exactly when
```
P=B−x,   Q=P+z,    x≥0,   x+|z|≤D−1.
```
These constraints make P,Q positive since 1≤d<a≤B, and give the cold history (a,P,|z|) followed by the hot value P+D−|z|.

## Wheel automaton and exact minimum

Use states (a,p) modulo 15, with p the residue of the prime at the beginning of the marked gap a. Require gcd(p,15)=gcd(p+2a,15)=1, including at the final state. A seam visits residues
```
p, p+2a, p+2(2a+B−x), p'=p+2(3a+3(B−x)+z).
```
Require both new residues to be units. For transition to (a',p') keep the least drop D with D≡a−a' mod 15 and D≥x+|z|+1. It suffices to try x in 0,…,14 and z in −7,…,7, since those representatives minimize the costs in their residue classes. The edge price is computed by rounding x+|z|+1 up to the given congruence.

Start the backward cost vector at the least positive representative of a at each state. One min-plus step gives the minimum starting height needed for one more seam. Taking its min after k steps gives L_B(k). Every actual chain must satisfy L_B(k)≤B. Conversely if this holds, choose a minimizing path, and recover actual anchors by accumulating its drops backwards from the positive terminal anchor. Those anchors are ≤B. The step data then give the needed integer seams. For the last mark, extend beyond its known gap a: choose P,Q separately from 0,…,14 to keep the next primes nonzero mod 15 (the new gaps are b=a+P,c=b+Q), then take a large final gap in an allowed residue. Since B≥14 both P and |P−Q| are cold, and a sufficiently large last gap makes the last depth-three value hot. This adds no further constraints at the earlier marks. All sites can be chosen odd, so mod 2 causes no issue. This proves the stated wheel exactness.

## Certified periods

The minimum required height has an exact translation by +15 after the following number of seams, starting at the indicated preperiod. The certificate is equality of the **entire** cost vector after subtracting its minimum; the recurrence commutes with adding a scalar, so one such equality proves the identity for all subsequent k.
```
B mod 15    0  1  2  3  4  5  6  7  8  9 10 11 12 13 14
preperiod   6  4  2  7  1  7  3  3  4  4  4  9  3  1  7
period      7  9  8  7  8  8  7  8  9  8  7  9  8  9  8
```
Consequently the maximum number of marks is (period/15)B+O(1), with different densities 7/15, 8/15, 9/15. For example B=1000 allows at most 468 marks and B=1001 at most 600; these are sharp on their respective 15-wheel templates. This tests the original gap row only, not derived prime-like residues.

## Replay

```js
const solve=(B,mod,K=400)=>{
const gcd=(a,b)=>b?gcd(b,a%b):a,norm=x=>(x%mod+mod)%mod;
const order=[];for(let a=0;a<mod;a++)for(let p=0;p<mod;p++)if(gcd(p,mod)===1&&gcd(norm(p+2*a),mod)===1)order.push([a,p]);
const ix=new Map(order.map(([a,p],i)=>[a*mod+p,i]));
const E=order.map(([a,p])=>{let row=new Map();for(let x=0;x<mod;x++)for(let z=-((mod-1)>>1);z<=mod>>1;z++){
 const P=B-x,q=norm(p+2*(3*a+3*P+z));
 if(gcd(norm(p+2*(2*a+P)),mod)!==1||gcd(q,mod)!==1)continue;
 const c=x+Math.abs(z)+1; 
 for(let a2=0;a2<mod;a2++){const j=ix.get(a2*mod+q);if(j===undefined)continue;const w=c+norm(a-a2-c);if(w<(row.get(j)??Infinity))row.set(j,w);}
}return [...row]});
let ds=order.map(([a])=>a||mod), seen=new Map(),ans=[];for(let k=0;k<=K;k++){const mn=Math.min(...ds);ans.push(mn);const norm=ds.map(v=>v-mn).join(",");if(seen.has(norm)){const [k0,m0]=seen.get(norm);return [k0,k-k0,mn-m0,ans]};seen.set(norm,[k,mn]);ds=E.map(row=>Math.min(...row.map(([j,w])=>ds[j]+w)));}
return ans;
};
for(let b=0;b<15;b++){
  const [pre,period,rise]=solve(b,15);
  if(rise!==15) throw [b,pre,period,rise];
  console.log(b,pre,period);
}
```
