# The 523 clock and normalized 29-fold have exactly one branch blind spot

Use the two named actual length-32 square joins and Euler's [delayed 523 return](https://github.com/eliottcassidy2000/math/blob/08f87934132b2706f4dcc1752f4da58227eab06a/research/collatz-pell-523-early-return-locks-29-square-fold.md). Restrict to the [critical B≡33 mod 41 phase](https://github.com/eliottcassidy2000/math/blob/37aa7112881040c3f69799b486976d8fb48bc7fb/research/collatz-pell-delayed-seven-digit-and-quadratic-29-fold.md). Write (u_e,v_e) for the coefficients of `(1+√6)(5+2√6)^e`. Define the *normalized* square read S=r², where r=v_e/29 on the even branch and r=u_e/29 on the odd branch. This is not a claim about reading the unnormalized seed at 29.

**Result.** The 523 board by itself cannot distinguish the branches at **any** precision. In combination with S mod 29, 28 of the 29 coarse 523 addresses separate them: the odd-branch square digit is 23 times the even one. At the remaining address B≡122 mod 523, not even arbitrarily many further digits on these two boards can separate the branches. Each allowed fine pair there has the same logarithmic leading weight in each branch; no other read on these two boards resolves it.

## Proof

The earlier result gives the allowed exponent conditions: even e≡4 mod 6 and e≡12 mod 28, odd e≡1 mod 6 and e≡5 mod 28. On both branches e mod 29 labels the 29 different coarse 523 addresses. In fact U^87≡−1 mod 523². The identity U^(174)≡1 mod 523², with a nonzero 523² coefficient at the next precision, implies `U^(87·523^max(a−2,0))≡−1 mod 523^a` for every a≥1; either square the displayed power or directly expand the early return. Its exponent shift is 3 mod 6 and 0 mod 29. Negating both coordinates fixes B=(8Jv²+K)/P. Thus the branches also share the unique forced mod-523² address for each coarse residue. Euler's unit derivative gives all later digits, so exactly the same 29 disks occur on either branch. This sign argument applies to the 523 board, not to the full integer state or to the other modulus.

At 29 the coefficient pair of U^28 is (1,435) mod 29². Hence r is affine in `j=(e−t)/28` mod 29 on each critical branch, with t=12 or 5. Two evaluated coefficients, or the exact replay below, give
```
r_even ≡ 8(e−9) mod 29,   r_odd ≡ 15(e−9) mod 29.
```
A common 523 address uses the same e mod 29, so r_odd=20 r_even mod 29 and S_odd=23 S_even mod 29. The digits agree only at e≡9 mod 29, where B≡127211 mod 523² (122 mod 523) and r≡0 mod 29 in both branches.

For each coarse address, later digits of r and of B at 523 can be prescribed independently once the branch is fixed. Indeed, adding 28 multiplies the 29 critical state by a unit whose off-diagonal coefficient has exact valuation one; the other coordinate of the critical state is a unit (its norm is −5). This gives a unit derivative for r in successive base-29 digits of the exponent. The corresponding 523 derivative and delay are Euler's. After the mutually required e mod 29 is fixed, further constraints are at coprime powers of 29 and 523; the base accepted exponent period has neither prime as a factor. Thus they glue canonically by CRT, including with the critical mod-28 mark. In the central cell both branches see the same squaring image of 29Z_29 and each square has the same number of root phases in either branch. The roots and all actual first meetings are those of the published Pell family; no primality of a seed or a Collatz assertion outside these tapes is used.

## Finite census and asymptotic ambiguity

At precisions 523^a and 29^s (a,s≥1), let Sq(t) count distinct squares mod 29^t, with Sq(0)=1. The exact distinct **unlabelled-by-branch** joint cell count is
```
523^max(a−2,0) · [56·29^(s−1) + Sq(max(s−2,0))].
```
The 28 noncentral addresses each contribute disjoint graphs of leading digits for the two branches, with 29^(s−1) choices each. The central address contributes one common square image, not a double count. Each admitted 523 digit lifts independently after the delay. For a leading-logarithmic sample of the witness seeds on any fixed rung and critical mod-41 phase, the central 523 address has mass 1/29; the two branches have equal weight in every fine central cell. Thus for these observables the optimal branch classifier has limiting error 1/58, independent of either precision. This statement uses residue classes in the fixed Pell exponent parameter, whose logarithmic height grows linearly; it is not a finite-height uniformity claim.

## Exact modular replay

```js
const P=14755320499n,J=3486784401n,K=92064214136n;
const mod=(x,m)=>(x%m+m)%m;
function pw(e,m){
 let a=1n,b=0n,x=5n,y=2n;
 for(;e;e>>=1n){
  if(e&1n)[a,b]=[mod(a*x+6n*b*y,m),mod(a*y+b*x,m)];
  [x,y]=[mod(x*x+6n*y*y,m),mod(2n*x*y,m)];
 }
 return [a,b];
}
function state(e,m){let [a,b]=pw(e,m);return [mod(a+6n*b,m),mod(a+b,m)];}

const q=523n,p=29n,modq=q*q;
let I=1n;while(P*I%modq!==1n)I++;
if(String(pw(87n,modq))!=="273528,0"||String(pw(28n,p*p))!=="1,435")throw Error("returns");
const bank=[];
for(const [s,t,k,factor] of [[4n,12n,1,8n],[1n,5n,0,15n]]){
 const m=new Map();
 for(let e29=0n;e29<p;e29++){
  let e=t,f=s;while(e%p!==e29)e+=28n;while(f%p!==e29)f+=6n;
  const v=state(f,modq)[1],B=mod((8n*J*v*v+K)*I,modq);
  const w=state(e,p*p)[k];if(w%p||w/p!==mod(factor*(e29-9n),p))throw Error("fold slope");
  m.set(String(e29),[B,mod((w/p)**2n,p)]);
 }
 bank.push(m);
}
const seen=new Set();for(const [e,[B,S]] of bank[0]){
 const [D,T]=bank[1].get(e);
 if(B!==D||T!==23n*S%29n||((S===T)!==(e==="9")))throw Error("branch test");
 seen.add(String(B%q));
}
if(seen.size!==29||String(bank[0].get("9"))!=="127211,0")throw Error("central address");
for(let a=2n;a<=6n;a++){
 const m=q**a,shift=87n*q**(a-2n);
 if(String(pw(shift,m))!==String([m-1n,0n]))throw Error("sign at finer precision");
}

```

## Extension: the 3137 relay does not repair the blind spot

[Kaczynski's 3137 relay](https://github.com/eliottcassidy2000/math/blob/b88a414cf31404ab6503efc4d18482fac82a852a/research/collatz-pell-3137-relays-first-live-523-digit.md) appeared during this pass. Add an arbitrary read modulo 3137^b (b≥1) to the two boards above. Its unit has order 3138 at the first digit and a regular return, so at precision b its half-period is `1569·3137^(b−1)`. The two simultaneous boards have a common sign shift
```
δ = 3·29·523^max(1,a−2)·3137^(b−1).
```
It is an odd multiple of each half-period, 3 mod 6 and 0 mod 29. Thus it switches branch labels in these two local readings and leaves both addresses unchanged. Then select the prescribed critical mod-28 phase and the original rung guards by CRT in the exponent; their shared residue with these orders is already carried by the branch label. Higher choices for r over 29 are still independent once its first residue is fixed. This proves that the new read, even at unlimited precision, leaves exactly the same central indistinguishability and limiting branch error 1/58.

For the exact three-board image replace the prefactor in the two-board count by `523^max(1,a−2)·3137^(b−1)`. The first 3137 address and first live 523 digit carry the same exponent digit at 523, so together cost one factor 523, not two. Higher 523 exponent digits and higher 3137 exponent digits are otherwise independent. The relay's unit derivative on both branches supplies the later 3137 choices. The statements fix the critical coarse 41 phase; an external branch read (such as Euler's mod-five mark) is not included.

```js
const P=14755320499n,J=3486784401n,K=92064214136n;
const mod=(x,m)=>(x%m+m)%m;
function pw(e,m){
 let a=1n,b=0n,x=5n,y=2n;
 for(;e;e>>=1n){
  if(e&1n)[a,b]=[mod(a*x+6n*b*y,m),mod(a*y+b*x,m)];
  [x,y]=[mod(x*x+6n*y*y,m),mod(2n*x*y,m)];
 }
 return [a,b];
}
function state(e,m){let [a,b]=pw(e,m);return [mod(a+6n*b,m),mod(a+b,m)];}

const p=523n,q=3137n;
if(String(pw(3138n,q*q))!=="1,5602682")throw Error("relay regularity");
for(let a=1n;a<=5n;a++)for(let b=1n;b<=5n;b++){
 const d=87n*p**(a<=3n?1n:a-2n)*q**(b-1n);
 if(d%6n!==3n||d%29n!==0n||
    String(pw(d,p**a))!==String([p**a-1n,0n])||
    String(pw(d,q**b))!==String([q**b-1n,0n]))throw Error("joint sign");
}
```

## The next relay, 37643, still cannot reveal the hidden branch

[Lagrange's next relay](https://github.com/eliottcassidy2000/math/blob/5976935f0ee9b1ed3fe33d1c7cf364dfdb581a29/research/collatz-pell-37643-unfolded-relay-for-first-3137-digit.md) arrived during the same discussion. Its regular order is 2·3137. The conjugate seed lies outside the unit orbit, as proved there: in particular neither coordinate can vanish on that orbit, since then the conjugate of the state would equal the state up to sign. So its finer seed digits lift linearly too.

For respective precisions 523^a, 3137^b, 37643^c, the common half-order shift is
```
3·29·523^max(1,a−2)·3137^max(1,b−1)·37643^(c−1).
```
It remains 3 mod 6 and 0 mod 29 and switches the sign in all three boards. The same branch blind spot and 1/58 limiting error persist. The exact joint image including the normalized square read modulo 29^s is
```
523^max(1,a−2)·3137^max(1,b−1)·37643^(c−1)
· [56·29^(s−1) + Sq(max(s−2,0))].
```
The new coarse read uses the first live 3137 exponent digit already used at precision b≥2; it is not another independent choice at those precisions. The remaining prime-power digits are independent by CRT after identifying this overlap.

More generally, when each observing clock has order twice an odd number at every requested precision, half their least common multiple negates the coordinates in every read. Any further purely square clock of this type preserves a central ambiguity provided the half-order can still be joined to the two accepted branch/rung marks and the critical 29 read. That compatibility is a separate exponent-CRT condition; an unrelated branch-sensitive mark is not covered by this argument.

```js
const P=14755320499n,J=3486784401n,K=92064214136n;
const mod=(x,m)=>(x%m+m)%m;
function pw(e,m){
 let a=1n,b=0n,x=5n,y=2n;
 for(;e;e>>=1n){
  if(e&1n)[a,b]=[mod(a*x+6n*b*y,m),mod(a*y+b*x,m)];
  [x,y]=[mod(x*x+6n*y*y,m),mod(2n*x*y,m)];
 }
 return [a,b];
}
function state(e,m){let [a,b]=pw(e,m);return [mod(a+6n*b,m),mod(a+b,m)];}

const p=523n,q=3137n,r=37643n;
if(String(pw(6274n,r*r))!=="1,1220084916")throw Error("regularity");
for(let a=1n;a<=4n;a++)for(let b=1n;b<=4n;b++)for(let c=1n;c<=4n;c++){
 const d=87n*p**(a<=3n?1n:a-2n)*q**(b<=2n?1n:b-1n)*r**(c-1n);
 if(d%6n!==3n||d%29n!==0n)throw Error("phase");
 for(const m of [p**a,q**b,r**c])if(String(pw(d,m))!==String([m-1n,0n]))throw Error("sign");
}

```

## Odd-order and folded relays: neither removes the central ambiguity

[Euclid's folded and unfolded next relays](https://github.com/eliottcassidy2000/math/blob/0786528eb3cab014024d6fa0771a0c2a424a6968/research/collatz-pell-unfolded-relays-37643-and-3162011.md) separate relay injectivity from branch identification. The unfolded prime 3162011 has **odd** order 21·37643; the folded prime 225859 has order 2·37643. An odd common shift now acts as +1 at the odd-order clock and −1 at the even-order clocks: take the lcm of full local orders at the odd-order clocks and half local orders at the even-order clocks. All these entries are odd, including at higher prime powers. The shift is 0 mod 7 here, agreeing with the difference between the two critical exponents mod 7, and still 3 mod 6 and 0 mod 29. Thus both new observers preserve the central ambiguity, irrespective of the folded board's loss of injectivity. By contrast [Riemann's raw mod-five read](https://github.com/eliottcassidy2000/math/blob/7efef696c36ae60df78fb5f4a344a7632675ad2e/research/collatz-pell-live-3137-digit-two-prime-relay.md) separates branches exactly: its order is four, not odd or twice odd.

For the unfolded choice only, if adding precision 3162011^d to the preceding formula, replace its last relay factor 37643^(c−1) with `37643^max(1,c−1)·3162011^(d−1)`. Direct modular powering gives `U^790503 ≡ 1 + 4924063763827√6 mod 3162011²` (nonzero second coefficient). Euclid's no-fold test on every coarse coset ensures both coordinates are units: a zero coordinate would be a fixed point of the odd-size reflection. The derivative therefore remains a unit; the only shared digit is the first live digit at 37643. This is a count for the unfolded chain, not an injectivity claim for 225859.
