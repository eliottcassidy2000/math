# One marked collision profile and unmarked pair counts reconstruct the clock

[Riemann's fourteen-runner alias](https://github.com/eliottcassidy2000/math/blob/899146df7a66f0aca13f0e082896a03e2916260c/05-knowledge/results/riemann_lrc14_identical_collision_block_profiles_distinct_safety_20261211.md) shows that even every unmarked collision block can miss safety. Marking the observer alone recovers the absolute offsets. The refinement here is that **one marked block profile plus the unmarked pair counts determines all signed integer offsets up to one simultaneous reflection**, even for an observer in the interior and with multiplicities. The whole unmarked block partition is unnecessary.

## Two data channels and one square

Translate the marked observer to zero. Let F(z)=sum_v z^v and F*(z)=F(z^-1). These are Laurent polynomials with integer coefficients, with repeated speeds counted with multiplicity. The marked block size at denominator q counts the offsets divisible by q. Its eventual constant is the multiplicity at zero; subtract this and invert divisor sums to recover B=F+F*.

The unmarked number of colliding pairs at the same denominator is a divisor sum of difference multiplicities. Its eventual constant is the number of pairs at identical speeds. Subtraction and divisor inversion recover C=FF*: the zero coefficient is the total number of runners plus twice the number of permanently colliding unordered pairs, and each positive coefficient counts ordered differences of the indicated positive size.

The exact identity is
~~~
 B^2 - 4C = (F-F*)^2 .
~~~
The integral Laurent polynomial ring is a domain. Its two square roots, if distinct, differ by global sign, and reconstruct (B±sqrt(B^2-4C))/2. In particular a purported alternative with the same data is F or F*. This resolves the signed reconstruction question, not a Lonely Runner lower bound.

**Upper-tail-only refinement.** Suppose R is the largest asymmetric positive offset (leading degree of D=F-F*). Once its sign is chosen, the coefficients of D^2 in degrees 2R,2R-1,...,R+1 determine in succession D_R,D_(R-1),...,D_1: at step j the new coefficient has nonzero multiplier 2D_R and all others are already known. Antisymmetry gives the negative coefficients. Leading zeros locate 2R if R was not known. Thus only the high autocorrelation coefficients are needed for signed recovery. In particular if R is the full marked radius M, one only needs pair-count denominators M<q<=2M, where there are no higher multiples and the pair count reads C_q directly after subtracting permanent collisions. This first case includes clocks with a unique farthest runner.

There is an alternative without any unmarked counts: use the two distance profiles about known distinct marks 0 and a. Then F* about a is z^(2a)F*, and subtracting the two folded profiles gives (1-z^(2a))F*. The polynomial ring has no zero divisors, so the two marks give exact orientation, not merely reflection up to simultaneous sign.

## A genuine distinction on a finite cyclic clock

On Z/mZ, suppose the observer side supplies the full **folded residue multiplicities** B and the pair side the full autocorrelation C, both now in Q[z]/(z^m-1). This is a statement about these full residue observables, not just subgroup collision sizes. By the cyclotomic CRT, there is one component field Q(zeta_d) for each d|m. In each, the same square identity fixes F-F* up to sign. Thus the exact rational signed candidate family consists of independent choices of inversion on every component where F-F* is nonzero. The components d=1,2 never carry a sign. For prime m only one sign can appear, so a full marked cyclic profile again suffices up to global reflection.

For composite m the ambiguity is real even for sets: in Z/8Z the two anchored sets {0,1,2,5} and {0,1,5,6} have identical B=(2,1,1,1,0,1,1,1) and identical C=(4,2,1,2,2,2,1,2), and are not reflections about zero. Both d=4 and d=8 carry a nonzero anti-invariant component; the two sets switch only one of those signs. More generally all componentwise choices can occur simultaneously for nonnegative integer multiplicities after scaling and adding a common constant multiplicity: start from the anti-invariant delta_1-delta_(-1), decompose by rational cyclotomic idempotents, clear their common denominators, and add a sufficiently large constant function. Every anti-invariant component d>=3 is then nonzero, and independently reversing it preserves the two observables and the common baseline.

## Exact finite check

~~~js
const A=[0,1,2,5],B=[0,1,5,6],m=8;
function profiles(S){
 const D=Array.from({length:m},(_,i)=>+S.includes(i));
 const b=D.map((x,j)=>x+D[(m-j)%m]);
 const c=D.map((_,j)=>D.reduce((s,x,k)=>s+x*D[(k+j)%m],0));
 return JSON.stringify([b,c]);
}
if(profiles(A)!==profiles(B)||
 String(A.map(x=>(m-x)%m).sort((x,y)=>x-y))===String(B))
 throw Error("cyclic alias");
~~~
