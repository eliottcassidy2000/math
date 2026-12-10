# Erdős #7: the lone 11-square branch closes at bank 131

December 10, 2026. Let \(Q\) be the lcm of a hypothetical finite cover by distinct odd moduli greater than one, and assume \(v_3(Q)\le2,\ v_5(Q)\le1\). Then either \(49\mid Q\), or at least two distinct primes in \([7,131]\) have squares dividing \(Q\). There is no cap on \(v_{11}(Q)\), and no restriction on any prime greater than 131.

If there is at most one square in the bank, the [earlier bank-53 certificate](https://github.com/eliottcassidy2000/math/commit/17162838ba713e60601e19c3b879a65fbaf6095a) forces it to be at 7 or 11. In the latter branch, run the same [exact shallow 3-by-5 hinge certificate](https://github.com/eliottcassidy2000/math/commit/ba1a7d12f6f40c59d66c5ec8f2dc6a65a26ecd2c) with a single edit to its cap assignments: give every prime in \([7,131]\) except 11 cap one; leave 11 and all later primes unrestricted. Keep the full infinite tail and all rounding directions. The exact output, in units of \(10^{-24}\), is
\[
 993236927486372833263405+5882404505913288657536
 =999119331992286121920941<10^{24}.
\]
The summands are the finite-stage upper bound and the unrestricted tail upper bound. Thus the certificate excludes arbitrarily deep towers at 11 in this single-square bank branch.

Reproduce by retaining the setup, run function, and schedule in the linked shallow hinge certificate and replacing its case loop by:

```js
const caps={};
for (const q of primes) if(q>=7 && q<=131 && q!==11) caps[q]=1;
const got=run(0,caps,schedule);
const expect=[0,"993236927486372833263405","5882404505913288657536","999119331992286121920941"];
if(JSON.stringify(got)!==JSON.stringify(expect)||BigInt(got[3])>=W) throw Error(JSON.stringify(got));
```

This is a restricted exclusion only. It does not exclude the lone-7-square branch, the two-square branches, or the deeper 3- or 5-towers.

## Shorter bank, same unrestricted exception

The same certificate already closes with the shorter bank through **113**. Set `q<=113` in the replay; the exact finite-stage upper bound is `993856969895994173400074`, the tail upper bound is `5901526712173968192006`, and their sum is `999758496608168141592080`. Thus the conclusion above strengthens to `49 | Q` or two squared primes through 113, with no condition on later primes or on the possible depth at 11. The 131-bank row remains a larger-margin independent profile.
