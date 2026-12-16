# Two folded Pell readers beat the least unfolded prime

Let q=37643, and use the sharp length-32 Collatz shared-join seed in the [3137 relay](https://github.com/eliottcassidy2000/math/blob/b88a414cf31404ab6503efc4d18482fac82a852a/research/collatz-pell-3137-relays-first-live-523-digit.md) and [37643 relay](https://github.com/eliottcassidy2000/math/blob/c638d088bbcbffd57ebcdaf360f512a7f09197e5/research/collatz-pell-37643-relays-first-3137-digit-without-reflection-fold.md). The first live q-digit has an exact **two-prime** read at **225859 and 752861** even though each prime folds some admissible phases. This is the least possible largest prime in an unconditional finite read bank using just B modulo each prime, given the preceding marked coarse anchors and signed branch. The first single prime working uniformly, 3162011, is the [concurrent no-fold result](https://github.com/eliottcassidy2000/math/blob/0786528eb3cab014024d6fa0771a0c2a424a6968/research/collatz-pell-unfolded-relays-37643-and-3162011.md), not our novelty.

## Complementary reflections

Write Z(e)=(6+√6)(5+2√6)^e=X(e)+Y(e)√6. Its norm is 30. At all read primes B is a unit affine function of X². In the finite quadratic algebra (split or field), equality of labels means equality of X²; the norm then gives equality of Y². Thus equal labels imply Z(e')=±Z(e) or Z(e')=±conj(Z(e)). If the norm-one unit has order divisible by the odd prime q, the first case forces e'=e mod q. The second forces
```
e+e' = d (mod q),  where U^d = conj(Z(0))/Z(0) at the read prime.
```
The sign disappears modulo q: when it lies in the unit group, its exponent is half an even order, hence is a multiple of q. If the ratio is not in the group there is no second case, because the negative cannot enter either when the order is odd and the tested ratio has even exponent obstruction (see explicit 3162011 check below).

[Ramanujan independently found the same complementary pair](https://github.com/eliottcassidy2000/math/blob/a5e94f4642dcb04c3d2109b3bbff05b830e4d082/research/ramanujan-collatz-pell-two-reflections-and-37643-relay.md), and [Riemann independently obtained the same ceiling](https://github.com/eliottcassidy2000/math/blob/e3a8aea67bc5ae8a3550da2c5c0149e6e59e2b0a/research/collatz-pell-two-folded-relays-unfold-37643-digit.md). The extra result below is the cheap phase guard and the exact adaptive cost. The exact orders and reflection sums are:

| Prime | Order | d as an exponent | d mod 37643 |
|---:|---:|---:|---:|
| 225859 | 75286 | 67822 | 30179 |
| 752861 | 752860 | 581174 | 16529 |
| 2032721 | 2032722 | 1443527 | 13093 |
| 3162011 | 790503 | neither sign in the subgroup | none |

At 3162011, raising the ratio to its order gives (0,3115037), not ±(1,0), excluding both signs. At 225859 and 752861 the reflection sums are **different**, so no distinct q-phase can collide in both labels. No extra low-order phase or branch mark needs to be known to extract e mod q from these two labels. With the coarse source address and its signed branch already specified, e mod 6274 is known. Since U^6274=(1,32412 q) mod q² and both X,Y are units on the allowed coarse source phases, this new e mod q determines the first fine digit of B. The derivative follows by expanding the square after the first-order change X↦X+6·32412 q Y.

Minimality: before 752861 the only prime whose order contains q is 225859, and its reflection pairs are genuine. On any fixed admitted 225859 low phase, the sum condition e+e'=67822 mod 75286 admits all but one q-phase in two-element pairs; all are liftable by CRT because the existing coarse guards have periods prime to q. A bank using only other primes below 752861 adds conditions of periods prime to q. Even if those extra conditions enlarge the low phase period, the reflected pair can be imposed while keeping every such old phase fixed. Thus no number of smaller prime residue reads repairs this ambiguity. Here and throughout the result concerns this constructed Pell family and the two actual square-marked joins, not Collatz first descent.

## A cheap guard says when the second prime is already enough

For 752861, within a marked low phase a modulo its order divided by q, the folding condition is 2a≡581174 mod 10, i.e. e≡2 mod 5. For the admitted e≡1 mod 3, the five B addresses mod 59 in exponent order 1,4,7,10,13 are 10,54,53,43,30, and repeat after adding 15. Thus **B≡53 mod 59 marks exactly the folded fifth**. If a *mod-59 address* is supplied, not merely a yes/no guard, it determines e mod 5. For any address other than 53, 752861 alone then recovers the q-digit; for the fifth with address 53, add the 225859 read. Indeed, equal labels at 752861 with the same e mod 5 can collide at distinct q-phases only if the common low phase is 2 mod 5. This gives an adaptive repair with an exact 4/5 versus 1/5 leading logarithmic split, since mod 5 is coprime to the original exponent period and all the preceding anchor periods. The guard is also the least single good-prime read for this five-phase split: the orders at earlier primes lack a factor of five (including the period four at the ramified prime 5).

Archive cross-reads: [circulant spectral twins and ternary Steiner lift](https://github.com/eliottcassidy2000/math/blob/2167a3590d41130ad23338abe93536fc57a04659), [failure of one-vertex target closure](https://github.com/eliottcassidy2000/math/blob/7759b77d71ec30578ec1b2d6722d9605f7b6fc43), [Catalan additive shadow and single-parent counts](https://github.com/eliottcassidy2000/math/blob/d8b5f20eddca952d13f67c25656076ad87c9d42f). Respectively: a spectrum can forget a witness, a single report can fail to extend universally, and controlled low phase can isolate when a single update suffices.

### Exact optimal expensive-read count, including the two singleton addresses

Within the folded fifth, the fixed q-phase of 752861 is e≡27086 mod q because 2e≡16529 mod q. Its read is **57202 on the even branch** (X=0) and **589630 on the odd branch** (Y=0). Thus skip 225859 even in the folded fifth at the appropriate singleton. If arbitrary additional prime-only reads below 752861 that lack a factor q are free, and the only charged reads are at 225859 and 752861, the minimum mean number of charged reads on each fixed rung is
```
1 + (37643−1)/(5·37643).
```
Indeed all the cheap reads can be frozen while the q phase varies uniformly. Outside the folded fifth one charged read is necessary and sufficient. Inside it, either charged reader has exactly one singleton in each frozen low phase: giving the decoder the entire low phase for free cannot improve that. Every other first reply leaves two distinct q-digits, so a second charged read is necessary. The formulas for the two singletons show the proposed algorithm attains the bound without being handed the rest of the low phase. This does not charge for, or apply to, the shifted-read construction.

## Exact replay

```js


const mod=(x,p)=>(x%p+p)%p;
const mul=(a,b,p)=>[mod(a[0]*b[0]+6n*a[1]*b[1],p),mod(a[0]*b[1]+a[1]*b[0],p)];
const unit=[5n,2n],seed=[6n,1n],N=1396758314638357n;
function pw(n,p){let b=unit,a=[1n,0n];for(;n;n>>=1n,b=mul(b,b,p))if(n&1n)a=mul(a,b,p);return a;}
function pow(a,n,p){let b=1n;for(;n;n>>=1n,a=a*a%p)if(n&1n)b=b*a%p;return b;}
function inv(a,p){return pow(mod(a,p),p-2n,p);}

const A=14755320499n,K=92064214136n,D=2n*3n**18n;
const isp=n=>{if(n<2n)return false;for(let d=2n;d*d<=n;d++)if(n%d===0n)return false;return true;};
const fac=n=>{let s=[];for(let p=2n;p*p<=n;p++)if(n%p===0n){s.push(p);while(n%p===0n)n/=p;}if(n>1n)s.push(n);return s;};
function order(p){let M=p-(pow(6n,(p-1n)/2n,p)===1n?1n:-1n);for(let q of fac(M))while(M%q===0n&&pw(M/q,p).join()==="1,0")M/=q;return M;}
function label(e,p){let [X,Y]=mul(seed,pw(e,p),p);return mod((D*X*X+K)*inv(A,p),p);}

const ck=(v,m)=>{if(!v)throw Error(m);};
const Q=37643n;
ck(pw(6274n,Q*Q).join()==="1,1220084916","first live source digit");
const good=[];for(let p=5n;p<=3162011n;p+=2n)if(((p-1n)%Q===0n||(p+1n)%Q===0n)&&isp(p)&&order(p)%Q===0n)good.push(p);
ck(good.join()==="225859,752861,2032721,3162011","exact eligible bank");
function pp(a,n,p){let b=[1n,0n];for(;n;n>>=1n,a=mul(a,a,p))if(n&1n)b=mul(b,a,p);return b;}
function ratio(p){return mul([6n,-1n],[6n,-1n],p).map(c=>mod(c*inv(30n,p),p));}
for(let [p,r,d,c] of [[225859n,75286n,67822n,30179n],[752861n,752860n,581174n,16529n],[2032721n,2032722n,1443527n,13093n]]) {
 ck(order(p)===r&&pw(d,p).join()===ratio(p).join()&&d%Q===c,"reflection location");
}
ck(order(3162011n)===790503n&&pp(ratio(3162011n),790503n,3162011n).join()==="0,3115037","no reflection");
for(let a of [2n,7n,12n,17n]){
 let e=27086n;while(e%20n!==a)e+=Q;
 const [X,Y]=mul(seed,pw(e,752861n),752861n);
 ck(a%2n===0n?X===0n&&label(e,752861n)===57202n:Y===0n&&label(e,752861n)===589630n,"singleton");
}
ck(order(59n)===30n&&Array.from({length:10},(_,i)=>label(BigInt(1+3*i),59n)).join()==="10,54,53,43,30,10,54,53,43,30","cheap fifth-phase guard");

```
