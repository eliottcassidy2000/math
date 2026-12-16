# An online negative-shadow policy: 120 odd inverses in 263 shortcuts

This improves the [15/35 repeatable policy](https://github.com/eliottcassidy2000/math/blob/7bb55ea9d58ef64f0fd213fac562e9ff812b62e9/research/collatz-negative-shadow-15-block-uniform-upper-bound.md) and uses the [exact conditioned first-spill compiler](https://github.com/eliottcassidy2000/math/blob/04f8a28113b46040405e08baa3d7988814287065/research/collatz-first-spill-exact-conditioned-ternary-reserve-budget.md). It is a constructive upper bound on the first-spill odd budget, not a sharp asymptotic or a proof of Collatz.

## An exact game with one digit withheld

Work in positive magnitudes of the negative inverse tree. An odd-inverse block of cost a consists of a−1 doublings then the odd inverse, taking N to (2^a N+1)/3. Restrict to 1≤a≤12 and require all block endpoints to be units modulo 3. For a b-digit observation r=N mod 3^b, the allowable parity of a is visible. Put D=3^(b−1). For such a legal a the next residue is in the three-element set t,t+D,t+2D with t=(2^a r+1)/3 mod D. All three are possible when we only know r, since 2^a is invertible mod 3. Their shared unit condition is visible at r. The controller chooses a, *then* the game allows the missing digit to vary. On the actual integer one simply reads the next b-digit observation and repeats. This ordering is the difference between an adaptive certificate and assuming access to arbitrarily many future digits.

Let F_0=0 on the units. Then F_{h+1}(r)=min_a(a+max_{j=0,1,2}F_h(t+jD)). At b=12 the ceiling for h=120 is **263**, attained in this game at r=164 (not asserted as an integer lower bound for the unrestricted tree). The output is a unit, hence blocks concatenate at every positive ternary unit and L(h)≤(263/120)h+O(1). A remaining single block can always cost at most four: try a=1,3 if N≡1 or 2,4 if N≡2; the targets cannot both vanish mod 3 since the even power between them is 4 mod 9.

There is also a stationary certificate using only eleven digits. Replace the transition cost a by 5a−11, and iterate
`P_{i+1}(r)=max(0,min_a(5a−11+max_j P_i(t+jD)))`
from zero. At iteration 176 the full vector agrees with the preceding vector, and its maximum is 44. The minimizing action therefore gives 5a−11≤P(r)−P(next), for every possible next digit. Telescoping gives the explicit bound (11h+44)/5, with a stationary choice at every step. The 12-digit block wins in asymptotic slope; the 11-digit potential has a smaller explicit overhead. Neither estimate predicts the full shortest-path endpoint fiber.

## Make the terminal gate free; application at prescribed ternary reserve

To finish at N'≡2 mod 3, reserve the last odd inverse and solve 2^a N≡5 mod 9 in 1≤a≤6 (2 generates the units mod 9). The resulting target is an uncharged unit, so this costs at most six shortcuts and proves the same asymptotic bound for the exact effective length E(h). It does not assert that such a terminal is on a shortest path.

For root 8^k m−5 with m≡1 mod8 and exact v=v_3(m), put h=2k−1+v. The conditioned compiler requires 2k+v+d odd steps including the fresh edge, where d is the least nonnegative integer with (2/3)^d 2^E < 8^k 3^v. The constructed shadow and the compiler's unit congruence give an infinite parameter progression for every k≥10 and v≥0, with eventual budget at most
```
[2+(83/60)/log_2(3/2)]k
  + [1+(263/120−log_2(3))/log_2(3/2)]v + O(1).
```
The k coefficient is **4.364823953…**, versus 4.849185485… from the 35/15 construction. The lower coefficient 2.2904887… from the known coefficient floor is not closed. No smaller-source claim is made about parameters outside the constructed congruences.

## Short replay (exact integer arithmetic)

```js
function verify(b,H,stationary) {
  const M=3**b,D=M/3;
  const U=Array.from({length:M},(_,i)=>i).filter(i=>i%3);
  // Store only the first child residue; the other two are one and two D farther.
  const T=new Int32Array(M*6).fill(-1),A=new Uint8Array(M*6);
  for(const r of U) for(let i=0;i<6;i++) {
    const a=(r%3===1?1:2)+2*i;
    const t=((2**a*r+1)/3)%D;
    if(t%3) { T[6*r+i]=t; A[6*r+i]=a; }
  }
  let F=new Int16Array(M),G=new Int16Array(M);
  for(let h=1;h<=H;h++) {
    let max=0,changed=false;
    for(const r of U) {
      let cost=30000;
      for(let i=0;i<6;i++) {
        const t=T[6*r+i]; if(t<0)continue;
        const a=A[6*r+i];
        cost=Math.min(cost,(stationary?5*a-11:a)+Math.max(F[t],F[t+D],F[t+2*D]));
      }
      G[r]=stationary?Math.max(0,cost):cost;
      changed ||= G[r]!==F[r];
      max=Math.max(max,G[r]);
    }
    [F,G]=[G,F];
    if(stationary&&!changed) return [h,max];
    if(h===H) return [stationary?0:h,max];
  }
}
if(String(verify(12,120,false))!=="120,263")throw Error("block");
if(String(verify(11,176,true))!=="176,44")throw Error("potential");
```

A useful next experiment is to compress the finite potential by ternary suffix equivalence and check whether paying for a variable number of revealed digits improves the ceiling. The analogy to the Gilbreath cap-three and cap-four first-turn ledgers is the preservation of a terminal mark under truncation, not an identification of the negative tree with actual consecutive-prime differences. The higher alias layers in the mod-19 table likewise do not supply the withheld ternary digit.
