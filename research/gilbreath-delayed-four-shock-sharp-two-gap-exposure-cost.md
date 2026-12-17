# The exact two-gap exposure cost of the delayed +4 shock

The [arbitrarily delayed wall break](https://github.com/eliottcassidy2000/math/blob/7f9aacfc03ce136180c31fc9979b03d57321978b/research/ramanujan-gilbreath-every-delayed-wall-break-single-four-shock.md) pads a synthetic tape by n gaps of two and then chooses a gap six and one larger gap. Here are **all** exposing tails of length two for that prefix, and the exact least cap in this restricted family. Compare the [one-shock tournament cooldown](https://github.com/eliottcassidy2000/translations/blob/3cafeb504956ef4f1de0d4b99319853d0d54e0ff/dirichlet-grh/append-only-single-shock-exact-cooldown.md): a repeated action can delay visibility of an initial perturbation, but the score balancing law is not imported into the absolute-difference fold.

Start at (2,3,5,9,11), append n≥2 gaps of 2, and raise the first of those gaps to 6 in the edited copy. Append two positive even gaps x,g to both tapes. Require both leading walls to be 1 after x, and after g require the original wall 1 but the edited wall different from 1. The complete list is
```
n even: x=6,  g=4n+10, 4n+12, 4n+14, 4n+16; edited wall 3,5,7,9.
n odd:  x=6,  g=4n+12, 4n+14;               edited wall 3,5.
n odd:  x=8,  g=6n+12, 6n+14, …, 6n+22;     edited wall 3,5,…,13.
```
Thus no one-gap continuation of the padded prefix exposes a break while the original wall stays 1, and among length-two tails the least possible maximum gap is **4n+10 for even n and 4n+12 for odd n**. The gap-six family in the original construction is optimal, even when the first of the two exposing appends is allowed to vary.

## Right-edge calculation

Omit the newest label from the right edge. Appending d sends a list e to (d,|d−e₁|,||d−e₁|−e₂|,…). The edges before x are
```
even n: (2,0^n,2,0,1),  (2,0^(n−2),4,0,2,0,1);
odd n:  (2,0^n,2,2,1),  (2,0^(n−2),4,4,2,2,1).
```
The odd edited zero run has length n−2, as the direct fold at n=3 shows. These states follow by alternating the two cases after a further 2. The final check at one appended gap starts each nonzero tail at |d−2|. In the even case original success restricts this to {0,2,4}, in the odd case to {0,2,4,6}. The edited tails pass all those values: in the even case the preliminary |4−u| just permutes {0,2,4}; in the odd case two applications preserve u≤4 and send 6 to 2. This proves the one-gap impossibility and restricts x to {2,4,6} or {2,4,6,8}, respectively. For x=2 the one-gap obstruction repeats at n+1. For x=4 the entire right edges merge, so no further waiting can reveal that edit.

For x=6 put F(v)=|v−4| and u=F^(n−1)(|g−6|). The common repeated part after the leading 6 leaves u. The even original sends F²(u) through the tail (2,2,1); the even edited sends u through the same tail. This tail passes exactly 0,2,4,6 on nonnegative even inputs. Since F²(v) equals v for v≤4, equals 8−v for 4≤v≤8, and equals v−8 for v≥8, the exposing u values are 8,10,12,14. In the odd case the original sends F²(u), the edited F(u), through (2,0,1); this tail passes exactly 0,2,4, giving u=10,12. In both cases u>4, so every earlier repeated-fold step is a plain subtraction by four, and |g−6|=4(n−1)+u. The negative branch for g is impossible. This gives the first two lines of the list.

For x=8 (odd n) the original and edited edges are (8,6^(n+1),4,2,1) and (8,6^(n−1),2,2,0,2,1). Put G(v)=|v−6| and u=G^(n−1)(|g−8|). The original passes iff G²(u)∈{0,2,4,6,8}; the edited passes iff u∈{0,2,4,6,8}. The formula for G² gives the exposing values u=10,12,…,20. They force |g−8|=6(n−1)+u, again with only the positive branch. The edited wall is then u−7. This gives the final line.

The classification is cutoff-free in x and g; it does not exclude longer exposing tails with a bounded cap or say that consecutive primes can realize the padding. In fact a long repeated-2 padding cannot be a run of consecutive primes beyond 3. This isolates the exact magnitude expense of that synthetic mechanism rather than bounding the genuine prime wall.

## Replay

```js
function app(e,d){const a=[d];for(const x of e)a.push(Math.abs(x-a.at(-1)));return a;}
let A=[2,0,2,2,1], B=[6,4,2,2,1], nchecks=0;
for(let n=1;n<=64;n++){
 if(n>=2)for(let x=2;x<=24;x+=2){
   const C=app(A,x), D=app(B,x);
   for(let g=2;g<=6*n+32;g+=2){
     const got=C.at(-1)===1&&D.at(-1)===1&&app(C,g).at(-1)===1?app(D,g).at(-1):1;
     let want=1;
     if(x===6){const low=4*n+(n%2?12:10), high=low+(n%2?2:6);if(g>=low&&g<=high)want=3+g-low;}
     if(x===8&&n%2){const low=6*n+12;if(g>=low&&g<=low+10)want=3+g-low;}
     if(got!==want)throw Error([n,x,g,got,want]);
     nchecks++;
   }
 }
 A=app(A,2);B=app(B,2);
}
console.log(nchecks);
```
