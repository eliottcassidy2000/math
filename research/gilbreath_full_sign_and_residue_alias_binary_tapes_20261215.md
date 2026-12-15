# Full comparison signs and any fixed residue bank can miss the Gilbreath wall

**Result for integer tapes, not for consecutive primes.** For every integer m≥2 and every desired delay there are two strictly increasing infinite tapes beginning 2,3. Their gaps are uniformly bounded by 2m+4, their complete iterated absolute-difference arrays agree cell-by-cell modulo 2m (including the input row), and they have **identical signs at every comparison**, including exact ties. One wall is always 1 after row zero; the other first fails after the chosen delay and fails infinitely often. Its only two wall values after row zero are 1 and 2m+1.

## Proof

Write D(a)_j=|a_(j+1)−a_j|. Choose any binary b with b_0=0. For H≥1 construct the increasing tape with first gap 1, followed by the even gaps 2(1+H b_j). It starts at 2,3 and all later entries are odd. Row one to the right of the wall is exactly the even gap list; in row t+1 for t≥1, the corresponding right-hand list is 2H D^t b by homogeneity and cancellation of the constant. On binary rows D is XOR and remains binary. Thus every comparison entirely to the right of the wall has H-independent sign, with ties, from the input onward.

The first wall comparison is positive, yielding 1. The next uses 2(1+H b_0)=2 and takes the wall to 1 again, with positive sign when the sign convention is right minus left. For t≥1 the next wall update is

    w_(t+2)=|w_(t+1)−2H (D^t b)_0|.

Bit 0 fixes the wall and has strictly negative right-minus-left sign; bit 1 toggles 1 and 2H−1 and has strictly positive sign. This remains true at H=1 where the two displayed values coincide but the two comparison signs do not. Therefore the whole sign array is independent of H. The value at row t+2 is 1+(2H−2)E_t, where

    E_t = XOR_(j=1,…,t) (D^j b)_0
        = XOR_(k=2,…,t+1) (binom(t+1,k) mod 2) b_(k−1).

The second equality is the hockey-stick identity over F₂ (using b_0=0). Take H=1 and H=m+1. The input rows are congruent modulo 2m because each gap difference is 2m b_j, and every other cell is congruent by the formulas or the identical comparison signs. One spike b_N=1 at N≥1 has no wall effect before row N+2. In that row the larger wall is 2m+1. There are infinitely many later failures by Lucas: binom(t+1,N+1) is odd whenever the binary support of N+1 lies in that of t+1. The first bad value is the smallest positive integer bigger than 1 congruent to 1 modulo 2m.

## What's new and what's not

The [actual-wall last-prime test](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath_actual_wall_last_prime_mod4_chart_countermodel_20261214.md) keeps a true finite prime prefix and changes its last prime, letting the replacement skip primes; it need not keep all the comparison signs. The [periodic-wheel remote spike](https://github.com/eliottcassidy2000/math/blob/6e60fcc79ca0f48e400ec3dc854b03bcc6efd262/research/gilbreath_remote_spike_after_periodic_wheel_tail_20261214.md) retains any specified finite prime prefix and finite wheel, but is not a full sign/residue alias. Here the stronger observation is pinned everywhere at once, and the countermodel has a fixed gap cap and infinitely many failures. Conversely the present construction does not even require that the odd labels be prime.

Taking 2m divisible by all watched moduli keeps every parity run and every watched odd divisibility run exactly identical between the two tapes. It does not give short-run estimates for either tape. It rules out deriving a wall height from a fixed family of congruences and comparison signs alone on arbitrary bounded-gap tapes. A local vertical cap smaller than 2m+1, a genuinely adaptive modulus, or a theorem exploiting consecutive primes can distinguish the possibilities. This is a height issue, not a missing sign. Compare the missing-coordinate audit in the [prime-square Witt model](https://github.com/eliottcassidy2000/math/blob/6b6d8e92fb5e5e546e5c8726e3ccb0bc76a98949/research/witt-all-prime-square-returns-hide-any-squarefree-ghost.md). No identification of the carriers is claimed. For the original wall reduction see [Odlyzko](https://doi.org/10.1090/S0025-5718-1993-1192979-9).

## Exact finite replay

All binary words of lengths 2–10 beginning in zero, and m in {2,3,6,15}: checked 274,400 residue cells, 229,360 comparison signs, and 32,776 Lucas wall values by recomputing the full absolute-difference triangles.

```js
for(let n=2;n<=10;n++)for(let q=0;q<(1<<(n-1));q++)
for(const m of [2,3,6,15]){
  const b=Array.from({length:n},(_,j)=>j?(q>>(j-1))&1:0);
  function triangle(H){
    let x=[2,3]; for(const z of b)x.push(x.at(-1)+2*(1+H*z));
    const rows=[x], signs=[];
    while(x.length>1){
      const d=x.slice(1).map((y,i)=>y-x[i]);
      signs.push(d.map(Math.sign)); x=d.map(Math.abs); rows.push(x);
    }
    return {rows,signs};
  }
  const a=triangle(1),c=triangle(m+1);
  a.rows.forEach((r,i)=>r.forEach((x,j)=>{
    if((x-c.rows[i][j])%(2*m))throw Error("residue");
  }));
  a.signs.forEach((r,i)=>r.forEach((x,j)=>{
    if(x!==c.signs[i][j])throw Error("sign");
  }));
  for(let t=1;t<n;t++){
    let e=0;
    for(let k=2;k<=t+1;k++)if((k&(t+1))===k)e^=b[k-1];
    if(c.rows[t+2][0]!==1+2*m*e)throw Error("wall");
  }
}
```
