# A width-seven moment collision and the exact Lucas parity widths

Use cumulative offsets x_0=0<x_1<...<x_w, with w gaps. Pin x_1, x_(w−1), and x_w. An “apex” here is the scalar left after taking absolute successive differences of the w gaps, not the leading wall of the full array beginning at prime 2.

## Three exact moments miss the width-seven apex

The [width-five and width-six moment separation](https://github.com/eliottcassidy2000/math/blob/e1956704f637a89c930e83fc6eb512dca7461033/research/heraclitus-gilbreath-moment-hierarchy-width-five-six.md) extends by one rung:

    (0,2,13,19,26,32,52,63)
    (0,2,14,17,28,31,52,63).

The four free offsets have common power sums 90, 2230, 59400. About the common center 45/2, their doubled deviations are ±19,±7 and ±17,±11. All odd centered moments vanish, and the equal square sums are 19²+7²=17²+11²=410. In the quartic of the free offsets, only the constant coefficient changes: the products differ by 1080, which gives a fourth-power-sum difference of 4320.

Both comparison tapes (left-to-right, successive rows) are

    + - + - + - / - - 0 + - / 0 - + - / + + - / + - / -.

Their apices are **1 and 7**, respectively. Four moments determine the four sorted roots by Newton identities, without the sign tape. The normalized integer minimum span is **63**, with two unordered colliding pairs at that span. There is no strict collision through span 85; the strict minimum is not claimed. The exact slice below tries every moment-matched free quartet and every choice of common pins, discarding a pair early only if its internal comparison tapes already differ.

All finite residue banks can be retained by scaling both tapes by the same multiple of their moduli. Taking an even factor also makes the offsets suitable for odd-prime spacing. Joint admissibility follows by using the same construction as the width-six paper: take the factor divisible by every prime up to 16 and put the two origins in its same residue class, further apart than either span. Larger primes cannot be covered by the 16 marked offsets. CRT guard primes can remove every spare position if Dickson's conjecture supplies the marked primes. These are templates only, not observed consecutive prime windows or a proof of Gilbreath's conjecture.

## The first moment alone sees the apex parity at exactly three families of widths

For w≥4, pinned offsets plus the first moment determine the apex **modulo 2** for every tape if and only if

    w ∈ {2^m−1, 2^m, 2^m+1 : m≥2}.

Indeed, absolute difference becomes ordinary addition modulo 2. Since each gap mod 2 is the sum of its two offsets, the apex is the w-th Pascal row applied to the offsets. The coefficient of x_j is 1 exactly when j is a binary submask of w, by expanding (1+T)^w modulo 2. For w=2^m−1, every coefficient is 1, so the apex parity is precisely the total offset-sum parity. For w=2^m and 2^m+1, all the nonzero coefficients are already pinned.

Otherwise write w=2^m+u with 2≤u≤2^m−2. Among the free sites, 2^m has coefficient 1 and u+1 has coefficient 0. Add an odd M at the former and subtract M at the latter. This preserves the first moment and changes the apex parity. It can preserve every residue in any fixed odd wheel: make M a multiple of its moduli and take the base offsets x_j=L(2^j−1), where L=2^w M. The comparison triangle at the base has every sign strictly positive (its gaps are L·2^j and successive ordinary differences retain those powers). Every formal forward difference of the offset perturbation has size at most 2^w M; since only two entries change, the bound is strict at order w≥4 and is smaller still at lower orders. Thus ordering and the full sign tape survive the edit. Checked for all 125 widths 4–128, with 327 strict witnesses across the unprotected widths for M=1,3,105. An even wheel that specifies each offset mod 2 already gives the entire required parity input.

This explains why the *first* moment is enough for parity at width seven despite three moments missing the integer apex. Both observed integers are odd for a structural reason, not because of the choice of quartet.

## Real widths: a missing constant coefficient always changes an apex

For arbitrary w≥4 and k=w−3 free offsets, there are even **strict** real chambers where k−1 moments cannot recover the apex. Start with the same geometric offsets and fix the pins. Let P(z) be the monic polynomial of the free offsets, and replace P by P+c for small real c. All its roots remain real, distinct, and in order. The first k−1 moments stay fixed by Newton's identities. For the ith free root, its derivative is −1/(P+c)'(x_i(c)). The derivative sign alternates with i. In the all-positive chamber the apex is the signed w-th forward difference of the offsets, with coefficients (−1)^(w−j) binomial(w,j), whose signs also alternate. Therefore every free contribution to the derivative of the apex has the same nonzero sign. The integer problem is the more restrictive one: these perturbations need not have rational, let alone integer, roots.

## Exact adaptive prefix budget for higher bits

There is a difference between a *named-slot* read and a *prefix subtotal* read. Fix any realizable strict comparison tape, let a_j be the signed linear coefficient of offset x_j on that tape, and suppose the sum of the free offsets and the boundary pins are given. A prefix read ending at free site j−1 returns the sum of free offsets up through j−1 modulo Q. The sharp number of additional prefix reads, even with feedback, is

    #{ j in [3,w−2] : a_j ≠ a_(j−1) (mod Q) }.

Indeed, summation by parts gives the apex modulo Q from the total plus exactly the listed subtotals. For necessity, run any purported reader on an integer point with large strict margins in that tape. Such points exist by scaling a rational point in the open chamber. An omitted cut at j permits an integer swap (+1,−1) on adjacent free offsets x_(j−1),x_j. All read subtotals (even if exact) and all comparisons are unchanged, so even adaptive reads have the original transcript, while the apex changes modulo Q. To preserve any prescribed odd wheel at Q=2^r, use (+M,−M) with M an odd multiple of the wheel and scale the base far enough.

At the all-positive tape of width w=2^m−1, take Q=2^r. Up to a global sign the coefficient is a_j=(−1)^j binomial(2^m−1,j). Its jump at j is (−1)^j binomial(2^m,j). For 0<j<2^m, the identity binomial(2^m,j)=(2^m/j) binomial(2^m−1,j−1) gives valuation m−v₂(j) since the second factor is odd. The required cuts are therefore **exactly the multiples of 2^max(0,m−r+1) in [3,w−2]**. There are none modulo 2 and exactly one modulo 4 for every m≥3. At width 15, the budgets at moduli 2,4,8,16,32 are 0,1,3,5,11. The cuts are tied to physical prefixes, not individual offset coordinates. This valuation rule was checked at all 4,359 eligible cut/modulus combinations for m=3 through 8 and r=1 through m+2.

## Parallel proofs and scope

[Pascal padding](https://github.com/eliottcassidy2000/math/blob/8698d314bd1aff2df7719d003601b94ed2ddfaf8/research/gilbreath-ideal-moment-aliases-pascal-padding.md) independently found the span-63 seed and propagates it; [Hardy's span/second-bit note](https://github.com/eliottcassidy2000/math/blob/78f22f3875ac0b13fc267f57108dfebcfbb97962/research/hardy-gilbreath-width-seven-sharp-span-and-mod-four.md) independently confirms the minimum and shows a mod-four failure on a tied tape. [Riemann's width-seven note](https://github.com/eliottcassidy2000/math/blob/a458fae534b3b2b32998e796f7b9ef69b1b34f49/research/riemann-gilbreath-width-seven-unit-apex-three-moment-collision.md) independently treats the real threshold and gives a strict integer witness at a larger span. [Shannon's modular-moment budget](https://github.com/eliottcassidy2000/abstract-structures/blob/e61103e0592987103baff03039d7872dfa436209/abstract-concepts/gilbreath-modular-moments-exact-named-slot-budget.md) independently gives the parity classification and studies named slots, rather than cut subtotals. [The actual width-six prime pair](https://github.com/eliottcassidy2000/math/blob/9908996095f7c2344b90e2ee7984b458b3bde94b/research/littlewood-gilbreath-two-moment-alias-on-actual-primes.md) is separate; this note does not realize the width-seven templates on consecutive primes.

## An archived 63 with a different carrier

The [square-sum/Zsigmondy/Chan–Pak ladder](https://github.com/eliottcassidy2000/math/blob/1c57c70210b839d62119fe159971ed117902d7a7/research/collatz-7-21-63-square-sum-zsigmondy-chan-pak-ladder.md) uses 63 as the first attained Hamilton-path count on 7·3^k and as the sum of the square-sum endpoints 31 and 32. Here 63 is an exact span, not a path count. The literal square-sum mechanism connecting the two free quartets is 410, not 63.

## Exact width-seven replay

~~~js
function search(k,H){
 const b=new Map(), p=Array.from({length:H},(_,x)=>Array.from({length:k-1},(_,j)=>x**(j+1)));
 const v=Array(k), m=Array(k-1).fill(0);let pairs=[];
 function go(i,l){if(i===k){let key=m.join(),a=v.slice(),q=b.get(key);if(q){for(const u of q)pairs.push([u,a]);q.push(a);}else b.set(key,[a]);return;}
 for(let x=l;x<=H-2-(k-1-i);x++){v[i]=x;for(let j=0;j<k-1;j++)m[j]+=p[x][j];go(i+1,x+1);for(let j=0;j<k-1;j++)m[j]-=p[x][j];}}
 go(0,2);
 function sg(x){let y=x.slice(1).map((z,i)=>z-x[i]),sig=0,zs=0;while(y.length>1){let n=[];for(let i=1;i<y.length;i++){let d=y[i]-y[i-1];sig=sig*3+1+Math.sign(d);zs+=!d;n.push(Math.abs(d));}y=n;}return [sig,y[0],zs];}
 const G=u=>sg(u)[0]; pairs=pairs.filter(([u,v])=>G(u)===G(v));
 let any=null,strict=null,na=0,ns=0;
 for(const [u,v] of pairs){for(let a=1;a<Math.min(u[0],v[0]);a++)for(let c=Math.max(u.at(-1),v.at(-1))+1;c<H;c++)for(let s=c+1;s<=H;s++){if(strict&&s>strict[0])break;let x=[0,a,...u,c,s],y=[0,a,...v,c,s],A=sg(x),B=sg(y);if(A[0]!==B[0]||A[1]===B[1])continue;let z=[s,x,y,A,B];if(!any||s<any[0]){any=z;na=0;}if(s===any[0])na++;if(!A[2]&&!B[2]){if(!strict||s<strict[0]){strict=z;ns=0;}if(s===strict[0])ns++;}}}
 return {k,H,sets:[...b.values()].reduce((t,a)=>t+a.length,0),pairs:pairs.length,any,na,strict,ns};}
const z=search(4,85);
if(z.sets!==1749060||z.pairs!==2990||z.any[0]!==63||z.na!==2||z.strict)
 throw Error(JSON.stringify(z));
console.log(z);
~~~
