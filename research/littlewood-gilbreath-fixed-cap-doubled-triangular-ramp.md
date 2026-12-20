# A doubled triangular ramp at fixed cap

The [one-defect top-height law](https://github.com/eliottcassidy2000/math/blob/82e094bfde915b01dcee44c0c3f242aa1fa53225/research/littlewood-gilbreath-top-height-one-defect-exact-cutoff.md) gives a short clock at height H-1. At height H-2 there is a different phenomenon: **for every fixed H>=9 with H not 1 modulo 3, there is an all-prime-admissible cone of depth at least 2H-15 attaining H-2**, whose attained raw cap is exactly H. This includes every large H divisible by 3, even when the top height has cooled particularly early. Unlike the [two-ramp family with a cap chosen by CRT](https://github.com/eliottcassidy2000/math/blob/7ed7ac0f6736ac1a83a610729d5cee0e3ec08589/research/shannon-gilbreath-triangular-ramp-infinite-admissible-unit-deficit.md), here the cap is supplied before the ramp length is chosen. It is a lower bound in the all-prime-admissible-template model, not a claim of prime-tuple realization.

Choose a turning point J<=H and take the half-gaps
```
H, 1,2,...,J-1,J,J-1,...,2,1.
```
For J>=2 the first row is H-1 followed by ones, the second is H-2 followed by zeros, and the apex stays H-2 at depth 2J-1. The same holds for every prefix of depth at least two. With T_y=y(y+1)/2, the offset set lies in
```
{0} union [H + {T_y}] union [H + J^2 - {T_y}],
```
since T_J+T_(J-1)=J². Thus for each odd prime q it is enough to find an offset H+t not zero mod q such that neither t nor J²-t is a triangular residue.

Write chi for the quadratic character. This is the same as finding two nonsquares z=8t+1 and C-z, with C=8J²+2. For C nonzero the number of ordered nonsquare pairs is
```
(q-2+2 chi(C)-chi(-1))/4 .
```
To see it, sum (1-chi(z))(1-chi(C-z))/4 over z different from 0,C. The mixed character sum is -chi(-1), by completing the square and using the elementary sum of chi(y²-a)=-1 for nonzero a (count factorizations of y²-v²=a). If C=0, then -1 is a square since (2J)²=-1; half of the nonzero residues give pairs. Consequently at every q>=11 there are at least two possible t, and the single offset zero cannot fill both. Modulo 2 all full offsets are even.

At q=3,5,7, testing triangular sets gives precisely the following sufficient requirements for this inclusion bound:
* q=3: J is nonzero mod 3; H is not 1 mod 3 as assumed.
* q=5: J is nonzero mod 5; if H=3 mod 5, also avoid J=±2 mod 5.
* q=7: if H=3 mod 7, avoid J=±1 mod 7; if H=5 mod 7, avoid J=±2 mod 7; otherwise no restriction.

These requirements depend only on H,J mod 105. In every eligible H class some J from H-7 through H passes, and the largest needed retreat is exactly 7 for this test (not necessarily for the actual finite offset set). The following replay confirms the maximum and the two worst residue classes.
```js
function good(H,J){
 const r=(x,m)=>(x%m+m)%m, a=r(J,5), b=r(J,7);
 return r(J,3)!==0&&a!==0
   &&!(r(H,5)===3&&(a===2||a===3))
   &&!(r(H,7)===3&&(b===1||b===6))
   &&!(r(H,7)===5&&(b===2||b===5));
}
let max=0, marked=[];
for(let h=0;h<105;h++)if(h%3!==1){
 let d=0;while(!good(h,h-d))d++;
 if(d>max){max=d;marked=[]}if(d===max)marked.push(h);
}
if(max!==7||marked.join()!=="3,38")throw Error([max,marked]);
```
With H>=9 this guarantees J>=2 and depth at least 2H-15. All smaller depths down to two also have an admissible prefix, so the claim is not restricted to a sparse depth progression. The argument uses only congruence avoidance. For any one template, CRT guards and a prime-tuples conjecture could enforce consecutive-prime realization; neither is claimed unconditionally.
