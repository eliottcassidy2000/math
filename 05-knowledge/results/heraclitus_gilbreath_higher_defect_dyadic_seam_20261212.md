# Larger Gilbreath defects: dyadic parity does not close the integer seam

**Proved for the one-defect front model, not the primes.** Starting from a constant age row, exact dyadic periodicity of the full integer row can fail in two different ways. Height 5 admits an integer transient with no change to the eventual period. Height 9 admits genuine period doubling beyond the exact parity period. For every finite height and every binary front, a fold calculation gives an exact finite replay of the otherwise infinite age row.

This extends [Nemenyi's exact size-six period theorem](https://github.com/eliottcassidy2000/math/commit/bf1706c70da0affc0c8744f9b05d4d282b04479b) beyond the initial integer height 3. The archive's [Gilbreath sea/Fermat tower](https://github.com/eliottcassidy2000/math/commit/7abf395692b24a8fda0b9c4d099982bb894d3d91) and [Pascal tower](https://github.com/eliottcassidy2000/math/commit/37bf82ebfd01b523826de064c4ad3edd3af6c8bb) supply the parity bank. [Ramanujan's fold criterion](https://github.com/eliottcassidy2000/math/commit/e546daf18f3cafd1fb93c335e7c52a7e66d23001) uses the same integer folds to test next-gap capacity; here an entire age block is one return map.

## Return map: the only extra clock is a reflection at each stage

Fix an integer H≥1. Start with v_0(j)=H for all j≥0. For binary front b_1,...,b_L, use v_l(−1)=b_l and v_l(j)=|v_l(j−1)−v_(l−1)(j)|. All states stay in [0,H]. Modulo two, the series at stage l has numerator (H mod 2) + sum_{i=1}^l b_i(1+z)^i and denominator (1+z)^(l+1). Thus all parity rows through stage L are purely Q-periodic, where Q is the least power of two ≥L+1. For odd H, the exact parity period at stage l is the least power of two ≥l+1, by the pole at z=1.

Suppose an input row is periodic with a block A=(a_0,...,a_(P−1)) starting just after any finite transient. Use the actual integer state x entering that block. Iteration at block boundaries is iteration of the map

    F_A = f_(a_(P−1)) ∘ ... ∘ f_(a_0),    f_a(x)=|x−a|.

Each f_a is 1-Lipschitz. On a finite periodic orbit the distances between any two states cannot decrease at any step: after a full return they must equal their original distances. Consequently F_A is an isometry on the orbit, and an isometry of a finite subset of the line either fixes its endpoints or exchanges them. It follows that the eventual boundary cycle has size at most two. In the two-cycle case, if the endpoints are x<y, *every* elementary fold must preserve the distance y−x along their trajectories. Therefore no fold threshold lies strictly between the two current states, and the product of the orientations on their moving interval is −1. Conversely, if the exact return map exchanges two different boundary states, the corresponding output blocks are different: the last entries themselves are exchanged. The signs are precisely the marked comparison chain from the signed-matrix approach. Parity retains only their effects mod 2 and cannot detect this reflection.

For a uniform horizon use Q as a period of the constant initial row. At every later stage enlarge the previous eventual period only by a factor of two if necessary. Since the period P used in each step is a multiple of Q, actual seam states are all in the same parity class (use j=−1 with value b_l at the initial seam). This gives at most floor(H/2)+1 possible seam states and at most floor(H/2) transient blocks per step. In particular:

    eventual period divides 2^L Q;
    the periodic tail begins at some T ≤ floor(H/2)(2^L−1)Q.

An exact adaptive read is smaller: start with P=Q and no transient, run through the previous row's recorded transient, then record F_A iterates until one seam state repeats, and keep the output blocks with their transient/period split. To decide whether any dangerous age occurs, inspect the transient and one integer period, not just one parity period.

A useful refinement: once an input row lies entirely in {0,1,2} and has nonzero parity, use any eventual period P that is a multiple of Q. Its periodic block contains a 1. The fold f_1 merges 0 and 2, and the odd fiber is already a singleton. Thus the full block map merges either initial parity fiber, even if earlier folds have changed the common parity at the time of that f_1. The same-parity seam reaches a fixed point after at most one block. The output remains ternary, has nonzero parity by the exact series whenever H is odd or the front has already contained a 1, and keeps P as a tail period. In particular no further period doublings are needed after this handoff; add at most one P-block of transient per subsequent layer.

## Two exact witnesses

* H=5, front `0010000000`, Q=16. The last incoming row is purely periodic with block `4110101031000000`. On it F_A(0)=2 and F_A(2)=2. The output first block is `4322110032222222`; all later blocks are `2100110032222222`. Exact *eventual* period 16 follows from the exact parity period, and the nonperiodic prefix is real (the first entries change from 4 to 2).
* H=9, front `010010110100`, Q=16. The last incoming row is purely periodic with block `4011200040010010`. Its return map has F_A(0)=2 and F_A(2)=0. The output alternates `4432000044433322` and `2210222222211100` from age zero. The parity period is exactly 16 and the integer period is exactly 32. The two matching parity blocks differ at every integer site, by 2. Thus even allowing a transient does not repair the parity-only period claim.

For these two witnesses the replay below checks that all prior rows close a 16-block in the integers, so no periodicity inference is based on visually matching several printed blocks. No minimality among heights or front lengths is asserted.

```js
function block(a,b){
  let x=b; const w=a.map(u=>x=Math.abs(x-u));
  return [w.join(""),x];
}
function witness(H,front,input,output0,output2,return2){
  let a=Array(16).fill(H);
  for(const c of front.slice(0,-1)){
    const [s,end]=block(a,+c);
    if(end!==+c)throw Error("previous seam");
    a=[...s].map(Number);
  }
  if(a.join("")!==input)throw Error("input");
  if(""+block(a,0)!==[output0,2].join(","))throw Error("return at 0");
  if(""+block(a,2)!==[output2,return2].join(","))throw Error("return at 2");
}
witness(5,"0010000000","4110101031000000",
        "4322110032222222","2100110032222222",2);
witness(9,"010010110100","4011200040010010",
        "4432000044433322","2210222222211100",0);
```

**Prime-specific gap.** The integers above are a bounded model with a single initial height, not consecutive prime inputs. [Chase–Hunter–Tao](https://arxiv.org/abs/2607.08712) isolate integer traps for the prime problem under a gap assumption. The new witnesses say that an argument for excluding them cannot lift the size-six exact dyadic seam unchanged to arbitrary defect height. One concrete next test is to classify which front words can produce a reflecting return map before ternary entry, using their exact marked folds rather than only the Pascal parity bank.
