# A cubic rail forced to switch at 3 still evades every finite wheel

The [two-offset stopping criterion](https://github.com/eliottcassidy2000/math/blob/0ceb86930521e72a08e5e087510d6d9e35d2e8fc/research/gilbreath-two-offset-polynomial-rail-exact-wheel-criterion.md) stops j³+j with offsets {0,1}, using primes 3 and 5. With offsets **{0,2}** the answer is opposite: every finite wheel allows an arbitrarily long run, although **neither fixed offset survives at prime 3**. The missing distinction is between one excluded residue and a pair of excluded residues at the named separation, the cubic counterpart of the [quadratic squareclass tail](https://github.com/eliottcassidy2000/math/blob/85e36e2b27de80a1cbbd03f541fa5657cb5fc4f7/research/gilbreath-live-seed-quadratic-tail-linear-gaps.md).

## Two missed cubic values, exactly two apart

For every prime p≥5 there is some t such that neither t nor t+2 is in the image of f(x)=x³+x over F_p. At the 170 primes from 5 through 1021 this is a direct finite check (below), including p=31. For larger p use the two cubics over F_p(t),

    X³+X−t,    X³+X−(t+2).

Their splitting covers over the t-line both have geometric group S₃: the degree-three polynomial map is connected, and a simple finite branch point gives a transposition. In characteristic greater than 3 there are precisely two finite branch points (the simple zeros of the discriminant) with order-two inertia, and infinity has order-three inertia. The two discriminants are −4−27t² and −4−27(t+2)². Their finite zeros are disjoint for p≥5 except p=31: subtracting gives t=−1 and then their common value is −31. In particular their geometric quadratic subfields are different (their ramified places differ), so their splitting fields are geometrically linearly disjoint: every nontrivial common Galois quotient of two S₃ fields would include the quadratic quotient. The geometric product group is S₃×S₃; the arithmetic product group is no larger, so the product cover is regular.

The compositum cover has degree 36, with four simple finite branch values of inertia order two. At infinity the two factors have tame inertia of order three, so the combined order over the algebraic closure is still three (tame local inertia is cyclic). Riemann–Hurwitz therefore gives

    2g−2 = 36(−2 + 4/2 + 2/3) = 24,   g=13.

Apply the finite-field [twist method for a named Frobenius class](https://www.cambridge.org/core/journals/bulletin-of-the-australian-mathematical-society/article/simple-proof-of-chebotarevs-density-theorem-over-finite-fields/72DECC8EB5E120B1218B4A3AC4129C62) to the conjugacy class (3-cycle,3-cycle). The twist is geometrically the same smooth projective genus-13 curve, hence has at least p+1−26√p rational points. At most 5·36=180 are above the branch set. For p≥1024 the lower bound exceeds 180, so some unramified rational t has both cubics irreducible, proving the pair of omissions. More precisely, at an unramified t with the prescribed class the twist contributes exactly |C_(S₃×S₃)(σ)|=9 rational points. Thus the number of such t is p/9+O(√p), with an absolute constant. For a general fixed nonzero separation d, the same calculation applies away from primes dividing 6d(16+27d²). Here only the separation 2 is checked at *all* primes ≥5.

## A switching word passing every wheel

Fix the mark β≡1 mod 3. At j≡0 mod 3, offset 2 is forbidden and offset 0 survives; at j≡1, offset 0 is forbidden and 2 survives; at j≡2 both survive. Use the fixed periodic choice e_j=2 when j≡1 mod 3, and zero otherwise. At p=2 both tracks are safe if β is odd, because j³+j is even. At every p≥5 choose β so that −β and −β−2 are the pair of missed values just proved. Then *both* tracks are safe at that prime for every j. CRT joins these choices for any finite wheel. Neither constant track can work modulo 3, but the switching word has no finite-wheel cutoff.

In particular every finite selected offset template is admissible, with the forced switches preserved if the translating start is taken in the indicated progression mod 6. Applying Dickson together with [interior composite guards](https://github.com/eliottcassidy2000/math/blob/568d3833fc6a071767ad7465c5edfe9aec933cd/research/gilbreath-consecutive-prime-run-translation-and-marked-overlap.md) is a conditional way to realize a specified finite template on consecutive primes; it is not an infinite sequence of consecutive primes. The fixed offsets begin 0,4,10,30,70,130,222. This is a growing cubic checkpoint model, not a fixed gap cap or an implication for the Gilbreath wall at 2.

## Finite replay

~~~js
let count=0;
for(let p=5;p<1024;p+=2){
 let prime=true;
 for(let d=3;d*d<=p;d+=2)if(p%d===0){prime=false;break;}
 if(!prime)continue;
 const image=new Set(Array.from({length:p},(_,j)=>(j*j*j+j)%p));
 if(!Array.from({length:p},(_,j)=>j).some(j=>!image.has(j)&&!image.has((j+2)%p)))throw Error(p);
 count++;
}
if(count!==170)throw Error(count);
~~~

A separate consecutive-prime scan through 15,000,000 (starts β≡1 mod 3 and prime values in range) found 21 matches to the first five offsets and none to the first six. The first five-checkpoint witness is β=367879, giving 367879,367883,367889,367909,367949. This finite scan is not needed for the wheel proof.
