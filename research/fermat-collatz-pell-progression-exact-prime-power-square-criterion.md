# The exact prime-power square test inside one Pell progression

**Application.** The length-75 landing-4 tape below, previously rejected by the [joint 7/31 test](https://github.com/eliottcassidy2000/math/blob/c742432630aa25cc69c70226c73aa2be13eb1d7e/research/fermat-collatz-first-block-landing-five-through-75-and-7-31-landing-four.md), is rejected by **343 alone**. The tests at 7 and 49 alone pass. The [whole-ascent exclusion through 75](https://github.com/eliottcassidy2000/math/blob/cae48f235beaf26b21a727bd04732886a7e1688f/research/collatz-third-square-join-exclusion-75-shared-suffix-and-pell-state.md) is unchanged. The general lemma below gives an exact local decision before enumerating any higher prime-power periods.

## Local power constraint turned into a ball

Let p≥5, U=5+2sqrt(6), and w(e)=u(e)+v(e)sqrt(6)=(1+sqrt(6))U^e. Work over the integral quadratic algebra at p, which may be split. Fix a single exponent progression e=e₀+Dt with U^D≡1 mod p. Write U^D=x+y sqrt(6) and s=v_p(y)≥1; its norm equation gives x−1∈p^(2s) Z_p. For every i≥0 the sqrt(6) coefficient of U^(Dp^i) has valuation s+i: on taking a pth power the linear term p y x^(p−1) has strictly smallest valuation among terms contributing to that coefficient. The rational coefficient remains 1 mod p^(2s+2i).

The norm u²−6v²=−5 shows that u,v cannot both be divisible by p (including p=5). If u(e₀) is a unit, v(e₀+Dt) ranges densely over v(e₀)+p^s Z_p. Otherwise u(e₀+Dt) ranges densely over u(e₀)+p^s Z_p. To prove either assertion, adding k p^i to t changes the chosen coordinate at digit s+i by k times a unit, modulo p^(s+i+1). The unit is the leading sqrt(6) coefficient of the unit increment times u in the first case, or times 6v in the second. The other terms have strictly higher valuation. Thus every next digit occurs exactly once over each preceding digit word. Valuation statements apply also to negative exponents since U has integral inverse.

For an affine-in-v² read Q(e)=a v(e)²+b, the closure of its local values is consequently exactly the image of

    alpha z² + beta,   z in z₀ + p^s Z_p.

In the first chart (alpha,beta,z₀)=(a,b,v(e₀)); in the second they are (a/6,b+5a/6,u(e₀)). Here a,b may be any p-adic integers. This retains the actual named exponent progression; it does not enlarge to the entire norm conic. If a rectangular CRT condition is a union of progressions, apply the test to each progression, not to a rearrangement of their digits.

## Square criterion

If alpha=0, test the constant. Otherwise:

- If v_p(z₀)=h<s, then z² has image z₀²+p^(s+h) Z_p. The normalized derivative is a unit at an odd prime. Thus Q has image the ball with center Q(e₀) and depth rho=v_p(alpha)+s+h. It meets the squares iff the center is itself square in Z_p or lies in p^rho Z_p. If it fails, precision v_p(Q(e₀))+1 suffices.
- If z₀∈p^s Z_p, put gamma=alpha p^(2s) and reduce to beta+gamma t². If beta=0 there is a local witness t=0. Otherwise put b₀=v_p(beta), c=v_p(gamma) and B,C for their respective unit parts. At least one of the following must hold:
  1. b₀ is even and B is square mod p.
  2. c<b₀, c is even and C is square mod p.
  3. b₀≥c, b₀−c is even, and either b₀ is even or −B/C is square mod p.

For the last case, choosing v_p(t)=(b₀−c)/2 makes the two terms tie. With even b₀ the nonsingular residue conic Z²=B+C T² has a point (there are p−chi(C) points over F_p); either Z or T is a unit, so one-variable lifting works. With odd b₀ a cancellation is necessary and exists exactly when −B/C is square; that root has nonzero derivative, and a suitable lift makes an even-valuation square (or gives zero). Away from a tie one term dominates and the first two conditions are exhaustive. A failing case is already detected modulo p^(max(b₀,c)+1), since there is no cancellation to higher valuation. Here “meets the squares” is a local test; it does not give an integer exponent with a global square. Density gives an integer exponent satisfying each finite prime-power congruence whenever the local answer is yes.

## Application: no need for the second prime

At landing 4 use the reverse word
```
001110001111110000101101101101101001101110110100111111110111111110101101011
```
The two original tapes force e≡0 or 5 (mod 8) from the dyadic phase ledger, independent of seam. The cleared third read reduces mod 7 to 3v², so e=0 fails. In the other phase, U^8≡1+196sqrt(6) (mod 343) and v(5)≡42. Thus every exponent e=5 mod 8 has v≡42 mod 49 and v²≡49 mod 343. The affine coefficients (a,b) are (38,0) modulo 343. Therefore Q(e)≡147 modulo 343, of valuation two and unit 3 mod 7, a nonsquare. Modulo 49 the residue is 0, so the single-prime exponent threshold is exactly 3 within this test. No exact rung, ternary or seam assumption was used after e modulo 8 is fixed.

The transfer from [Smith first failed jet to earlier Collatz tapes](https://github.com/eliottcassidy2000/math/blob/fa9d1e019fa32a98724235ca877f1223413a9b98/research/collatz-three-tapes-first-lift-smaller-vetoes.md) is strengthened here: the actually reachable square set is determined by a progression ball, not by a new sweep of its higher residue clock. Compare [full digit vs square-bit visibility](https://github.com/eliottcassidy2000/abstract-structures/blob/0a698ac2eafa10a1edcdde4a2f07c7d252f8bec1/concepts/guarded-computation/collatz-exact-rung-visibility-prime-and-prime-power.md): this veto refines the value on the same branch without reading another dyadic exponent bit.

## Replay

```js
const w="001110001111110000101101101101101001101110110100111111110111111110101101011";
const m=(x,p)=>(x%p+p)%p;
const mul=([a,b],[c,d],p)=>[m(a*c+6n*b*d,p),m(a*d+b*c,p)];
const power=(k,p)=>{let x=[1n,0n],u=[5n,2n];for(;k;k>>=1n,u=mul(u,u,p))if(k&1n)x=mul(x,u,p);return x;};
let c=-7n,H=1n;
for(const x of w){c*=2n;if(x==='1'){c-=H;H*=3n;}}
const D=16n,P=14755320499n,J=3n**20n,K=92064214136n;
const ca=27n*(2n**BigInt(w.length)+H),co=c-7n*H,F=D*H*P;
const a=8n*J*ca*F,b=(ca*K+D*co*P)*F;
const p=343n;
const u=power(8n,p),v=mul([1n,1n],power(5n,p),p)[1];
if(u.join()!=="1,196"||v!==42n||m(a,p)!==38n||m(b,p)!==0n)throw Error("phase");
for(let e=0n;e<56n;e++){
 if(e%8n!==0n&&e%8n!==5n)continue;
 const v=mul([1n,1n],power(e,p),p)[1],q=m(a*v*v+b,p);
 if(e%8n===5n?q!==147n:q%7n!==3n*(v*v%7n)%7n||v%7n===0n)throw Error("phase value");
}
if(mul(u,power(48n,p),p).join()!=="1,0")throw Error("period");
```

The following independent check verifies the diagonal rule in 2,432 small cases at the stated decisive precision:
```js

const mod=(x,m)=>(x%m+m)%m;
function pow(a,n,p){let z=1;for(;n;n>>=1,a=a*a%p)if(n&1)z=z*a%p;return z;}
function sq(a,p){return pow(mod(a,p),(p-1)>>1,p)===1;}
function vali(x,p){let n=0;while(x%p===0){x/=p;n++;}return [n,x];}
function rule(beta,gamma,p){
 if(beta===0)return true;if(gamma===0){const [b,B]=vali(beta,p);return b%2===0&&sq(B,p);}
 const [b,B]=vali(beta,p),[c,C]=vali(gamma,p);
 if(b%2===0&&sq(B,p))return true;
 if(c<b&&c%2===0&&sq(C,p))return true;
 return b>=c&&(b-c)%2===0&&(b%2===0||sq(-B*pow(mod(C,p),p-2,p),p));
}
let tested=0;
for(const p of [5,7,11]){
 for(let b=0;b<=3;b++)for(let c=0;c<=3;c++){
   const N=p**(Math.max(b,c)+1),S=new Uint8Array(N);
   for(let y=0;y<N;y++)S[y*y%N]=1;
   for(let B=1;B<p;B++)for(let C=1;C<p;C++){
    const beta=B*p**b,gamma=C*p**c;
    let brute=false;
    for(let y=0;y<N;y++)if(S[(beta+gamma*y*y)%N]){brute=true;break;}
    if(brute!==rule(beta,gamma,p))throw Error([p,b,c,B,C]);
    tested++;
   }
 }
}
console.log(tested);

```
