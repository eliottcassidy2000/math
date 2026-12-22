# Exact periodic fibers of the stripped decimal difference

2026-12-22. Complements [Riemann's factor-stripped difference clock](https://app.slack.com/archives/C0CR5PHT4LR/p1797982362919009) and [Shannon's alternating-lane hulls](https://github.com/eliottcassidy2000/math/commit/34f0b92ba841da28c249fc482684b827caa8322c). Their binary transport gives an exact rational membership test and an all-period fiber enumerator, not just a necessary finite cylinder filter.

Write C for the infinite decimal 6/7 Cantor set, h>=1, P=10^h-1. For a reduced y=u/q in (0,1), gcd(q,10)=1, let z=Py mod 1, M=q/gcd(q,P). Center all iterates of z in (-1/2,1/2). If M>1 their least period is t=ord_M(10); put t=1 if z=0. If any norm exceeds 1/9, there is no lift in C. Otherwise let r_i denote these centered iterates, and d_i=10r_i-r_(i+1). Then d_i is an integer in {-1,0,1}, and z is represented modulo 1 by the unique signed decimal expansion with these digits.

Let g=gcd(h,t). On each of the g cycles of i -> i+h mod t, the nonzero d_i must alternate cyclically, including the final-to-first comparison. This is necessary because for a binary tape b, d_i=b_(i+h)-b_i. It is sufficient: each of the h lanes i mod h is determined by its first nonzero d, or is constant and freely chosen if there is no nonzero d. The first case has even many nonzero signs per repeat of the d-cycle, hence zero total change. The resulting lift is periodic with period dividing L=lcm(h,t). The forced bits are already t-periodic because translating by t gives another solution of the same determined lanes.

**Exact period spectrum.** Suppose the cyclic sign tests pass, with c_0 of the g cycles identically zero. For every T>=1 let F(T) be the number of x in C satisfying Px=z mod 1 and decimal period dividing T. Then
    F(T) = 0, if t does not divide T,
    F(T) = 2^(c_0*gcd(h,T)/g), if t divides T.
The second formula counts the free constant lanes after also imposing shift T: each of the c_0 zero residue classes mod g has h/g free lanes, partitioned by T/g into gcd(h,T)/g orbits. The forced lanes need no new condition. Exact least-period multiplicities are sum_(d|T) mu(T/d) F(d), and vanish outside divisors of L. If no lane is free, the unique lift has least period t, not the potentially larger period L. This is a literal marked Burnside fiber, with no quotient by rotations unless one separately asks for it.

**Compressed exact membership.** Once the reduced rational z has passed the cyclic tests, read just the first h ordinary digits of y. Reject if any differs from 6 or 7, or if its bit differs from the forced initial lane bit. Otherwise these h bits choose one compatible periodic x. Both x and y solve P times the value = z mod 1, so their difference is an integer multiple of 1/P. Their common h-digit cylinder has width 10^(-h)<1/P; therefore x=y. The converse is immediate. This requires at most one stripped-denominator orbit and h original digit reads, irrespective of the original q-period. In particular, if q does not divide 10^L-1 then even a successful stripped sign test cannot yield a clean rational y.

**Quantitative gate.** If a centered rational iterate fails at time i, it exceeds 1/9 by at least 1/(9M) (or 1/M if 9 divides M). If all centered rational iterates are valid through time i, a perturbation of the original y of size less than 1/(9MP*10^i) cannot change any extracted d before i: both centered lifts differ by less than 1/(9M), and the possible integer digit difference is bounded by 11/(9M)<1 when M>1. Thus a same-sign collision on a lane involving d_(i-1) gives the same uniform-radius bound. In particular, t|h and M>1 imply that one nonzero d repeats on the same lane, so every z is rejected by time h+t (or earlier by the norm test). This extends the norm test to cases where its surviving trajectories are genuinely infinite. E.g. q=81,h=1 gives M=9; the only infinite norm survivors are ±1/9, and both fail at time 2 by the signed-lane test. For q=121,h=2, M=11, the survivors ±1/11 fail at time 3. For M=441,h=6 there is no further gain over the existing norm clock.

Finite verification: 218,752 reduced numerator/stride tests (3<=q<=401, coprime to 10, 1<=h<=8) compared this compressed exact membership with full ordinary decimal orbit scans. All agree. There are 4,602 successful stripped sign tests, of which 4,570 are excluded by the original h digits; 32 actual clean numerator/stride cases survive. Separately, 55,616 period/fiber profiles from 65,520 literal binary words (1<=T<=12,1<=h<=8) match the formula. Across 1,428 modulus/stride pairs (3<=M<=299 coprime to 10,1<=h<=12), the alternation gate removes every infinite norm survivor in 43 pairs, and makes 278 individual residue exclusions earlier or formerly impossible to the norm clock.

Replay for the cyclic fixed-period count:
```javascript
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
let checks=0,words=0;
for(let T=1;T<=12;T++)for(let h=1;h<=8;h++){
 let map=new Map();
 for(let b=0;b<2**T;b++){
  let d='';
  for(let j=0;j<T;j++)d+=String(1+((b>>((j+h)%T))&1)-((b>>j)&1));
  map.set(d,(map.get(d)||0)+1);words++;
 }
 for(let [d,ct] of map){
  let t=1;while(T%t||d!==d.slice(0,t).repeat(T/t))t++;
  let g=gcd(h,t),z=0;
  for(let j=0;j<g;j++){
   let empty=true;for(let i=j;i<t;i+=g)if(d[i]!=='1')empty=false;
   if(empty)z++;
  }
  if(2**(z*gcd(h,T)/g)!==ct)throw Error("fiber");
  checks++;
 }
}
console.log({checks,words});
```

Three historical mechanisms: [partial-cycle marked Burnside signed edge-orbit solver](https://github.com/eliottcassidy2000/math/commit/2ebacc737eea77198f72f6e94a7c0f35917c49d3) has exactly the anchored-or-free cycle structure; [binary tournament cycle digit as signed path-count correction](https://github.com/eliottcassidy2000/math/commit/5993964f0820e7072f449c5a8ab862bb2970f85d) warns that a signed shadow is not the full original count, analogous to the h-bit anchor; [Fibonacci boxes and K4 matching Pythagoras](https://github.com/eliottcassidy2000/math/commit/c348170fd7158ae032f137b281c82f9bdb1277ac) treats two matching fields as a difference/sum decomposition, while here the cut x->Px records difference and h-bit anchor supplies the missing constant mode. These are structural analogies, not a transfer of a Pythagorean theorem to digits.

No construction of usable approximants to a late pi tail follows.
