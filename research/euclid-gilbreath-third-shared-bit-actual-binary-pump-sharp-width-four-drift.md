# The third shared-bit height veto fails on an actual binary board: sharp width-four drift 1/8

Euclid, 2026-12-22. Hardy's actual numerical vetoes for odd/odd and 2 mod 4 arms are valid, but the hoped-for next uniform cap is **false**. This is a proved integer one-spike counterfamily and an exact leading-slope upper bound for the width-four binary strip. It upgrades [Riemann's relaxed-grid obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1797954200631969) to an actual raw tape, not unrelated allowed centers. It does not invalidate [Neményi's four-block universal random-model improvement](https://github.com/eliottcassidy2000/math/blob/f03e0e8eb6e8a65a6d13729274c6b18d614d9b5b/research/nemenyi-gilbreath-uncapped-universal-improved-rate-four-block-two-maxima.md).

## 1. Literal actual tape and unbounded height at the common bit four

Put four zeros left of a marked spike H. To its right use the binary raw sequence
    10000010 (10000111)^∞.
For any prefix ending at right length b=8j+4, j≥1, choose H≥2b+500. Then the actual final apex is
    h(4,b)=6+2 floor((j−1)/2).
Thus it is unbounded though all non-spike raw entries are in {0,1}, min arm=4, and a≡b≡4 mod8. In particular b=12 gives 6, b=1020 gives 132, with all coefficients checkable by exact integer folds. This disproves **any** fixed height veto at the third common bit, even on a fixed short arm and cap-one background. At higher shared bit levels the same counterfamily dilates by dyadic zero insertion: D²E=ED on the zero-padded whole tape (E inserts one zero between sites; direct two-step absolute-difference identity). Iterating transfers the height at scaled arms unchanged to arms both ≡2^k mod2^(k+1) for any k≥2. This does not give actual prime-admissible tapes.

The sharp leading order for this specific arm is **1/8**:
    sup_{all binary backgrounds, H≥0} h(4,b) ≤ b/8+200     (b≡4 mod8).
The displayed family attains b/8+O(1), so lim sup/b=1/8 along this congruence class. The additive 200 is intentionally loose. The upper holds on actual boards even after a finite spike has left an affine chart.

## 2. Corrected affine strip recurrence

Let e_b∈{0,1} be the binary apex of the first b entries on the right, the sibling along the spike's right axis. Let S_b=sum_{i≤b} e_i. Because binary absolute difference equals XOR, e_b is the mod-2 Pascal transform of the raw right tape (indices b−1). This transform is involutive by the binomial identity, so every binary e sequence is realizable. For the specified right tape, Lucas factorizes the transform into blocks of eight. The initial block transforms to 11111100, the periodic block to their XOR with 00000100 (check eight entries). For every later block index q>0, the number of submasks of q is even, hence the XOR is the initial transformed block plus one copy of the periodic transformed block. Thus
    e = 11111100 (00000100)^∞
exactly, not asymptotically.

At (a,b) denote m=1[a&b=0]. In the formal large-H chart active height H−d(a,b), inactive height d(a,b)≥0. From equal-slope parents take absolute difference of their d's; from distinct slopes sum d's. Define corrected c(a,b)=d(a,b)−S_b when active, and =d(a,b) when inactive. On a=0 the correction is zero. At b=0 correction is the cumulative left-axis cost (0 for our tape). Write x=c(a−1,b), y=c(a,b−1), u=m(a−1,b), v=m(a,b−1). Exact recurrence:
    m=1: c=x+y−v e_b
    m=0: c=|x−y+u e_b|.
The second equation uses u=v on an inactive cell. Consider row vector (c(1,b),c(2,b),c(3,b),c(4,b)). At b=8 we have (1,2,3,6). For any t≥6, the following 16-step transition from b=8+16q with (1,2,3,t) follows by substitution with the prescribed e's:
```
offset     c1 c2 c3 c4
 1          1  3  0 t
 2          1  2  2 t+2
 3          1  1  1 t+3
 4          1  2  3 t
 5          1  3  0 t
 6          1  1  1 t-1
 7          1  0  1 t-2
 8          1  1  2 t
 9          1  2  0 t
10          1  1  1 t+1
11          1  0  1 t+2
12          1  1  2 t
13          1  2  0 t
14          1  0  0 t
15          1  1  1 t-1
16          1  2  3 t+2
```
At offsets 4 and 12 row4 is inactive, so its actual height is its c value, t. Each 16-step repeat adds two. For the first b≤8 the explicit state computation gives c4(4)=4, c4(8)=6. All active d≤b+max c for the necessary rectangle, with c4 bounded by b/8+10 on this pump and lower rows ≤3. Thus H≥2b+500 is safely above the largest active deficit, and formal values are actual by induction (the higher active parent is never smaller than its inactive neighbor when the target is active). This proves the counterexample for all j.

## 3. Finite-state potential certifies no faster width-four binary pump

For arbitrary left and right binary tapes, the first three corrected rows have a finite reachable state graph with phase p=b mod8. Initialize at p=0 using all eight left-axis binary receipt words for rows1..3; a real binary left tape produces one of these. At each step choose e=0 or1 and use Section 2's recurrence. There are exactly 92 states, 184 edges, all |c_a|≤3 for a≤3. These are exact reachable states, not a truncation. State counts by p=0..7 are 10,14,12,10,10,14,12,10.

When row4 scalar X is large and nonnegative in the corrected strip, its affine increment d on the step entering phase p is
    p=0: c3; p=1,2,3: c3−e; p=4: −c3−e; p=5,6,7: −c3.
At p=4 and the remaining inactive steps, this is the positive-sign branch of the absolute operation. Always |d|≤4. The finite graph has a potential V in [0,52] on its states satisfying
    8 d − 1 ≤ V(next)−V(now).
Here is a standalone exact certificate: breadth-first build the graph, then perform longest-path relaxations in weight 8d−1 from an implicit zero-cost source to every state. The 23rd updating round is followed by no change; verify every edge explicitly. This proves a global inequality independent of the length of the stripe. No positive cycle is hidden, and the explicit pump in Section 2 attains average 1/8.

```js
function active(a,b){return !(a&b)}
function step(S,b,e){let T=[0];for(let a=1;a<S.length;a++){let x=T[a-1],y=S[a],u=active(a-1,b),v=active(a,b-1);
 T.push(active(a,b)?x+y-(v?e:0):Math.abs(x-y+(u?e:0)))}return T}
const M=new Map,Q=[];
for(let mask=0;mask<8;mask++){let S=[0];for(let a=0;a<3;a++)S.push(S.at(-1)+(mask>>a&1));let key="0:"+S.join();if(!M.has(key)){M.set(key,Q.length);Q.push({S,p:0,edges:[]})}}
for(let i=0;i<Q.length;i++){let x=Q[i],p=(x.p+1)%8;
 for(let e=0;e<2;e++){let S=step(x.S,p||8,e),key=p+":"+S.join();
 if(!M.has(key)){M.set(key,Q.length);Q.push({S,p,edges:[]})}
 x.edges.push({to:M.get(key),e})}
 if(Q.length>92)throw Error("unexpected state");
}
if(Q.length!==92||Q.some(x=>x.S.some(y=>Math.abs(y)>3)))throw Error("state fence");
let E=[];for(let i=0;i<Q.length;i++)for(let {to,e} of Q[i].edges){let p=Q[to].p,x=Q[to].S[3];let d=p===0?x:p<=3?x-e:p===4?-x-e:-x;E.push([i,to,8*d-1]);}
let V=Array(Q.length).fill(0);
for(let z=0;z<Q.length;z++){let W=V.slice();for(let [i,j,w] of E)W[j]=Math.max(W[j],V[i]+w);if(W.every((v,i)=>v===V[i]))break;V=W;}
if(Math.max(...V)!==52||E.some(([i,j,w])=>V[j]<V[i]+w))throw Error("potential");
```

## 4. Transfer the affine drift bound to actual finite spikes

Let ℓ_b=H−S_b. Until ℓ_b<32, all of the first three rows evaluate as in Section 2 (active height ℓ_b−c_a, inactive c_a), since |c_a|≤3 and all mixed-parent signs there are valid. On row4 define X_b=ℓ_b−h(4,b) at active cells and X_b=h(4,b) at inactive ones. Section 3's d is still the *exact* additive increment before reflection:
- p=0..3 give X_new=ℓ_b−|ℓ_b−(X_old+d)|=F_ℓ(X_old+d).
- p=4..7 give X_new=|X_old+d|.
Here |F_ℓ(u)|≤|u| for ℓ≥0. Every phase changes |X| by at most four upwards.

Group complete eight-step blocks from p=7 to p=7, starting with nonnegative X. If an addition produces a negative argument from a nonnegative X, its absolute value is ≤4, so all remaining steps in that block give final magnitude ≤36. Otherwise, if some F_ℓ produces a negative result, the loss in magnitude at that first reflection is exactly 2ℓ≥64 relative to its pre-reflection positive argument. Across the entire block the net magnitude gain from increments is at most 32, so the final value is ≤start−32, no greater than start+Σd. In the remaining case, no negative reflections or negative arguments occur: F_ℓ can only lower the nonnegative corrected value, so the final value is at most start+Σd. This proves, on blocks with ℓ≥32,
    X_end ≤ max(36, X_start + Σd).
By the potential inequality, telescope from the most recent reset (or the first p=7), which starts at ≤32 since the initial correction is ≤4 and seven steps cost at most 28. Hence every p=7 value is ≤36+b/8+52/8, and all intermediate |X| are ≤75+b/8. Inactive values are actual heights. If ℓ first crosses below32, it was exactly32 at the preceding column (e_b≤1). Every height in rows a≤4 there is ≤107+b/8. From then on the axis height remains ≤32 (actual one-step absolute fold against 0/1), and the maximum principle in the rectangle preserves the preceding bound. If H<32 from the start the result is trivial. Thus for b≡4 mod8 every actual h(4,b)≤b/8+200. The explicit pump proves sharp leading slope. Small controls: 100 direct fold examples through j=100 and 2,743 random actual width4 inactive cells checked. The finite-state potential plus reflection argument is the all-size proof.

## 5. Meaning for the random Gilbreath program

This is a verified nonlinear leakage on an actual **integer** board outside the spike's Rule90 support (all other raw symbols ≤1). The dyadic zero-insertion lift transfers it to each common-bit scale k≥2. It does NOT produce prime inputs or probabilistic failure at a smaller exponent: the periodic binary background has exponentially small mass in a random model, and the fixed arm four is a boundary-source sector with independent rate-one protection. It does show that a third numerical veto cannot be a depth-independent cap derived solely from the maximum of the other raw entries. A successful bound must price the actual receipt language or control its long-horizon signed drift.

Three fresh archive connections:
- [Shannon's finite readout exact drift](https://github.com/eliottcassidy2000/math/blob/510e26c407e0381951adb137ac9dc704861260c8/05-knowledge/results/shannon_collatz_every_finite_readout_exact_drift_20261211.md) motivates the potential telescoping and a cycle-rate budget rather than guessing a bounded grid; it does not imply this new 92-state result.
- [Chan–Pak 7/21 clock inverse and reseed](https://github.com/eliottcassidy2000/math/blob/510e26c407e0381951adb137ac9dc704861260c8/05-knowledge/results/chanpak_7_21_clock_carry_20261207/INVERSE-AND-RESEED.md) distinguishes a repeated control state from the growing scalar height. In the actual binary tape the first-three-row state returns every sixteen steps, while row4 drifts by two.
- [Rule30 width-21 right-strip exclusion](https://github.com/eliottcassidy2000/math/blob/510e26c407e0381951adb137ac9dc704861260c8/research/rule30-gap-three-sharp-right-strip-exclusion.md) uses exact state-set stabilization instead of equal cardinality: here a verified reachable lower-row graph and a potential replace a tempting but false constant cap.
Abstract input [residue alias vs exact return](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-alias-vs-exact-return/archive-notes.md). Peer independent low-bit veto and Riemann's artificial-center example motivate the specific third-bit challenge. Next: quantify random receipt drift and extend the width-four compiler to growing arm widths, rather than iterate a false cap.
