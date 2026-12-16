# Two individually blind Pell boards recover the branch

**Proved for the actual sharp 32-step square-join family.** On the critical mod-41 phase, each raw seed read modulo 199^a or modulo 601^b, individually at any precision, has identical distributions on the two Pell branches. The two first digits together recover the branch **and** the exponent modulo 25. No direct read at 5 is used. This also holds inside the [523/normalized-29 blind cell](https://github.com/eliottcassidy2000/math/blob/b9917f1092c181c13581267cfef5e7da1ef21f86/research/heraclitus_collatz_pell_523_29_branch_blind_spot_all_precisions.md).

Write β=1+√6, U=5+2√6, and u_e+v_e√6=βU^e. The seed is B=(8·3^20 v_e²+92064214136)/14755320499. At the [critical phase](https://github.com/eliottcassidy2000/math/blob/37aa7112881040c3f69799b486976d8fb48bc7fb/research/collatz-pell-delayed-seven-digit-and-quadratic-29-fold.md), e≡40 (even) or 61 (odd) mod 168, hence 16 or 13 mod 24. The fixed-rung exponent guard, the central 523/29 condition and the 3137 relay have no factor of 5, 199 or 601 in their periods. So CRT leaves e mod 25 and later 199- and 601-adic digits free at every rung k≥7.

| Prime | Order t of U | n such that βU^n=−conj(β) | Matching even j to odd j′, mod 25 |
| ---: | ---: | ---: | :--- |
| 199 | 200 | 53 | j′=3−j |
| 601 | 300 | 365 | j′=15−j |

Equality of two raw seed digits is equality of v². The norm −5 implies equality of u², so the states are equal up to sign or up to signed conjugation. Within a branch the sign shift t/2 has the wrong phase mod 8 (at 199) or 12 (at 601). The conjugate is also impossible within a branch: e+f≡n mod t/2 would require 1 mod 4 at 199 (same-branch sums are 0 or 2) or 5 mod 6 at 601 (same-branch sums are 2). Consequently each board identifies j=e mod 25 within a branch. Between branches, an exponent difference is odd, so the same-state and common-sign options are impossible (t/2 is even). The signed conjugate condition reduces to the two different reflections in the table: the non-25 part of e+f≡n mod t/2 is already fixed by the critical phase. The two identifications cannot both hold. Each board by itself uses the same 25 addresses on either branch; the joint bank has 50 distinct cells.

For higher digits, U^t is (1,82·199) mod 199² and (1,425·601) mod 601², in coefficient-pair notation. Neither u nor v vanishes on either read orbit, since a zero would give a signed conjugacy within the same branch. Binomial expansion now gives a unit first variation of v² when stepping by t, and one more output digit when the step is multiplied by one more p. Thus each coarse address fills the same entire p-adic ball with uniform conditional weights on both branches, while the two higher digit choices are independent by CRT. At precisions 199^a, 601^b the exact joint count is 50·199^(a−1)·601^(b−1). The classification claim applies only to these Pell witnesses and their conditional exponent weights, not to generic Collatz seeds.

This differs from [the two folded 37643 relays](https://github.com/eliottcassidy2000/math/blob/a5e94f4642dcb04c3d2109b3bbff05b830e4d082/research/ramanujan-collatz-pell-two-reflections-and-37643-relay.md): here each of the two boards is **completely branch-blind**, even at unlimited precision, and individually bijective on its within-branch digit. What conflicts is the way the two branch copies are identified. The actual first meetings and rung lifting are those of the [sharp witness](https://github.com/eliottcassidy2000/math/blob/ea3096b37329654059637945fa94aa5d83c777e4/research/collatz-two-actual-square-joins-length32-pell-witness.md).

## Exact replay

```js
const mod=(x,m)=>(x%m+m)%m;
function pw(e,m){let a=1n,b=0n,x=5n,y=2n;for(;e;e>>=1n){
 if(e&1n)[a,b]=[mod(a*x+6n*b*y,m),mod(a*y+b*x,m)];
 [x,y]=[mod(x*x+6n*y*y,m),mod(2n*x*y,m)];
}return [a,b];}
const check=(ok,msg)=>{if(!ok)throw Error(msg);};
for(const [p,t,n,c] of [[199n,200n,53n,82n],[601n,300n,365n,425n]]){
 for(let d=2n;d*d<=p;d++)check(p%d!==0n,"prime");
 check(pw(t,p).join()==="1,0","order");
 for(let q of [2n,3n,5n])if(t%q===0n)check(pw(t/q,p).join()!=="1,0","exact order");
 const [a,b]=pw(n,p);
 check(mod(a+6n*b,p)===p-1n&&mod(a+b,p)===1n,"reflection");
 check(pw(t,p*p).join()===`1,${c*p}`,"derivative");
 const bank=[16n,13n].map(s=>{
  const out=[];for(let e=s;e<600n;e+=24n){const [x,y]=pw(e,p);out[Number(e%25n)]=String(mod((x+y)**2n,p));}
  check(new Set(out).size===25,"injectivity");return out;
 });
 for(let j=0n;j<25n;j++)check(bank[0][Number(j)]===bank[1][Number(mod(n-j,25n))],"pairing");
}
```
