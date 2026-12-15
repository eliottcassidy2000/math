# The Gilbreath excess-gap cone does not need a wall of ones

**Proved at every depth, without a primality or Gilbreath-wall assumption:** every affine deformation in the previously found two-parameter cone preserves the complete sign board of every even-gap tape starting 2,3,5,7,11. Exact completeness among *all* competing tapes still requires a right-edge tie in each later prefix. The distinction closes an unnecessary hypothesis in the [finite full-fiber theorem](https://github.com/eliottcassidy2000/math/blob/2a7969d69b4dfe7e0ca196605ee1f1393cd1f7f2/research/heraclitus_gilbreath_actual_prime_full_sign_excess_gap_ray_20261215.md).

## Odd parity is a unit buffer

Let the even gaps after 2→3 be g, and replace them by `1+w+lambda(g-2)`, where `0<w<2lambda`. The gap 2→3 stays 1. In particular the early marked labels are `x=4+w` at 5 and `y=6+3w+2lambda` at 11. The constraints are exactly x>4 and y>4x−10. All gaps stay positive. The initial strict comparison giving the second wall cell requires w>0; the depth-four comparison requires 2lambda>w. Thus the cone is sharp for this affine family already on the five-label prefix.

Use absolute-difference row numbers starting at 0 for the original tape. From row 2 on, every off-wall cell is multiplied by lambda, since the affine offset on the first row's even gaps disappears after an interior difference. The first-row off-wall comparisons are preserved by lambda>0 as well. Let W_r be the reference wall in row r and E_r its reference off-wall driver. For r≥2, W_r is odd and E_r is even, so `|W_r-E_r|>=1`; no wall tie is possible. The transformed wall in row 2 is w while the original is 1. Normalize the transformed wall by lambda and write its difference from W_r as e_r. Since `|e_2|=|w/lambda-1|<1`, the absolute difference never crosses a comparison boundary:
`e_(r+1)=sign(W_r-E_r)*e_r`.
Consequently every future sign is preserved, whatever the actual wall heights. In unnormalized form the wall equals `lambda W_r + s_r(w-lambda)`, where s_r is a product of the already present reference signs (s_2=1). If the wall happens to be one, this specializes to the two heights w and 2lambda−w; it does not require the wall to be one.

For example the increasing, prime-labelled but nonconsecutive input (2,3,5,7,11,29) has reference last wall 9. With w=1 and lambda=4 the deformed tape has the same complete signs despite the failure of the reference wall-one hypothesis.

## Consequences

* This gives an **infinite** sign-and-residue alias of the actual consecutive-prime tape, with no unproved wall premise. Put w=1 and lambda=1+t/2 for a positive multiple t of 210. Label n transforms to `p_n+t((p_n-3)/2-(n-1))` for zero-based n≥1 (and 2 stays fixed). Every label and every triangle cell retain their old residue modulo 210, the whole sign board agrees, and the fourth wall value changes from 1 to 1+t. All surrogate labels after 7 pass the wheel through 7. The surrogate is not a consecutive-prime sequence; this does not disprove Gilbreath.
* For any length, **if every right edge after the initial five labels has a tie**, the same cone is the *whole* sign fiber with 2,3 fixed. The sign constraints and tie at 7 force the initial parameters and q at 7=2x−3. For each later endpoint, its earliest tie has coefficient ±1 on that new label because each preceding right-edge sign is strict. This determines the endpoint uniquely once earlier labels are fixed, and the constructed affine example realizes it. The induction does not assume a bound on any wall height.
* Thus the [rational prime-tape rigidity result](https://github.com/eliottcassidy2000/math/blob/1febda5cc57c9b73401623b5a93782558bf309f4/research/ramanujan_gilbreath_rational_prime_tape_bounded_omega_rigidity_20261215.md), based on [Shiu’s strings of consecutive primes](https://doi.org/10.1112/S0024610799007863), would imply rigidity among infinite increasing prime-labelled competitors from the terminal-tie hypothesis **alone**. The missing tie hypothesis is finite-tested, not proved. The rational theorem is needed only for this conditional uniqueness, not for the infinite surrogate alias.

## Replay

36,000 integer comparisons across 6,000 synthetic odd tails (5,956 have a height exceeding one somewhere on the wall). Exact signs and the absolute normalized-wall defect law checked:

```js
function board(p){
 let a=[...p],w=[a[0]],s=[];while(a.length>1){let d=a.slice(1).map((v,i)=>v-a[i]);s.push(d.map(Math.sign).join(","));a=d.map(Math.abs);w.push(a[0]);}return [s.join(";"),w];}
let seed=619,n=0,fail=0,example;
const rnd=()=>((seed=Math.imul(seed,1664525)+1013904223|0)>>>0);
for(let i=0;i<6000;i++){
 let p=[2,3,5,7,11];while(p.length<6+(i%21))p.push(p.at(-1)+2*(1+rnd()%37));
 const [s,w]=board(p);
 if(w.slice(1).some(x=>x>1)){fail++;example??=[p,w];}
 for(const [wn,lam] of [[1,1],[1,4],[7,4],[9,5],[3,7],[13,7]]) {
  const b=p.map((q,j)=>j===0?2:3+(j-1)*(1+wn)+lam*(q-3-2*(j-1)));
  const [t,v]=board(b);if(s!==t)throw Error(JSON.stringify({p,b}));
  for(let j=2;j<p.length;j++)if(Math.abs(v[j]-lam*w[j])!==Math.abs(wn-lam))throw Error("wall defect");
  n++;
 }
}
console.log(JSON.stringify({n,fail,example}));
```
