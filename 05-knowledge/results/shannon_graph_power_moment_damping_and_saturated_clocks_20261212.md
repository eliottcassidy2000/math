
# Arithmetic clock padding hides all raw moments without hiding the law

For an odd part M of a fixed graph-power exponent, let G_M=1/gcd(M,2^k−1) at a uniformly sampled degree k modulo ord_M(2). Its mean α(M) governs the [root-target exponent](https://github.com/eliottcassidy2000/math/commit/c3bc4693c066d83712ca4caab73e58102417a109). This is a law of the degree readout, not of random graphs at a jointly growing M. [Littlewood's collision](https://github.com/eliottcassidy2000/math/commit/e9620897b9d281001d60f8399984461c263e4faf) gives α(105)=α(5607)=3/7, with different laws.

## All raw positive moments can be damped; total variation is unchanged

Fix any two odd parts M,N and put L=lcm(ord_M(2),ord_N(2)). For Y increasing, append the common background

    W_Y = ∏_(r≤Y, r prime, r∤L) (2^r−1).

The factors are pairwise coprime. They do not meet MN: any prime divisor common to 2^r−1 and MN would have order exactly r, which would put r in L. Every nontrivial divisor of 2^r−1 has order r. Thus its reciprocal-gcd factor is one with probability 1−1/r and (2^r−1)^(-1) with probability 1/r. The degree clocks are all independent by CRT, both of each other and of the old bank. In each enlarged law the observation is an independent product of the old observation with the common background Z=G_W.

The map (a,b)→ab on these reciprocal divisors is injective across the union of both old supports, by coprimality: split the denominator into its part supported on W and its part supported on MN. Hence

    TV(G_(M W_Y),G_(N W_Y)) = TV(G_M,G_N)       exactly at every Y.

On the other hand E Z^s=∏_(r≤Y,r∤L)[1−1/r+(2^r−1)^(-s)/r]. By [Mertens's prime-product theorem](https://eudml.org/doc/148244), it is bounded above and below by positive multiples of 1/log Y, uniformly in s≥1 (the extra factors relative to the rough-prime product have uniformly convergent product). Therefore

    sup_(s≥1) |E G_(M W_Y)^s−E G_(N W_Y)^s| = O_L(1/log Y).

Equality of the means, if present originally, survives exactly. For 105 and 5607 all positive moments become arbitrarily close under the common background, but total variation stays **25/66**. For any fixed s>1 the gap of *mean-normalized* moments, when nonzero, is instead multiplied by E Z^s/(E Z)^s = Θ_(L,s)((log Y)^(s−1)). Thus keeping an exact rational read or calibrating the normalization distinguishes operations that all bounded raw moments can fail to resolve stably.

## Saturated banks have an explicit constant and the sharp suppression scale

Use the different bank U_Y=lcm_(1≤r≤Y)(2^r−1) and put P_Y=∏_(p≤Y)(1−1/p). Let C_s=Σ_(d≥1) 1/[d(2^d−1)^s]. Then for each fixed s≥1,

    E G_(U_Y)^s ∼ C_s P_Y ∼ C_s e^(−γ)/log Y.

To see this, for any finite order L' consider the primes dividing L'. Untruncated geometric valuations on this finite prime set have exactly the same truncated law as a uniform degree modulo L'. The part D of the modeled degree supported on those primes has probability P/d at every such d, where P is their rough-prime product. All tests modulo orders dividing L' only depend on D. In the saturated case ord_(U_Y)(2)=lcm(1,…,Y), since the order for 2^r−1 is r when r≥2. Thus the expectation divided by P_Y is exactly

    Σ_(d with all prime factors ≤Y) 1/[d gcd(U_Y,2^d−1)^s].

Each fixed d eventually has gcd=2^d−1. For smooth d>1 with largest prime r, the gcd is at least 2^r−1. The sum of 1/d over d with largest prime r is (r−1)^(-1)∏_(p<r)(1−1/p)^(-1)≤1, by enlarging the product to all integers from 2 to r−1. This summable majorant across r, and the finite-prime geometric majorant within each r, justify passing to the limit. For s=1, C₁≈1.2420621.

In fact if F(X)=min_(1≤M≤X,M odd) α(M), then

    C₁ e^(−γ) ≤ liminf_(X→∞) log log(X) F(X)
               ≤ limsup_(X→∞) log log(X) F(X) ≤ 2 C₁ e^(−γ).

For the lower bound, let R be the primes dividing ord_M(2). The geometric formula and gcd≤2^d−1 give α(M)≥ B(R), with
B(R)=∏_(r∈R)(1−1/r) times the sum of 1/[d(2^d−1)] over R-smooth d. Adding a prime to R can only decrease B: for each old d, the added sum over powers of the new prime is at most the original term times the geometric sum. Adjoin all primes ≤log X. The primes already in R above log X have reciprocal sum ≤1/log log X, since their product is ≤ord_M(2)≤X. Their extra Mertens factor is 1+o(1), and the new smooth sum tends to C₁. For the upper bound, take Y a sufficiently small constant times √log X so U_Y≤∏_(r≤Y)2^r≤X, then use the saturated limit. These bounds determine the order of the smallest attainable α, but not its leading constant.

## Replay

Exact rational replay of the 105/5607 pair, its independent Mersenne padding through three fresh primes, and saturated periods through Y=10:

```js

const gcd=(a,b)=>b?gcd(b,a%b):a;
const f=(a,b)=>{const d=gcd(a<0n?-a:a,b);return [a/d,b/d]};
const add=([a,b],[c,d])=>f(a*d+b*c,b*d);
const mul=([a,b],[c,d])=>f(a*c,b*d);
const sub=(a,[c,d])=>add(a,[-c,d]);
const abs=([a,b])=>[a<0n?-a:a,b];
function law(n){
 const M=new Map;let y=1n,h=0n;do{y=y*2n%n;h++;const r=gcd(n,y-1n);M.set(r,(M.get(r)||0n)+1n);}while(y!==1n);
 return [h,new Map([...M].map(([u,c])=>[u,f(c,h)]))];
}
function moment([_,p],s){let y=[0n,1n];for(const [r,u] of p)y=add(y,mul(u,[1n,r**BigInt(s)]));return y;}
const X=law(105n),Y=law(5607n), ps=new Set([...X[1].keys(),...Y[1].keys()]);let tv=[0n,1n];
for(const x of ps)tv=add(tv,abs(sub(X[1].get(x)||[0n,1n],Y[1].get(x)||[0n,1n])));
tv=mul(tv,[1n,2n]);
console.log({x:[String(X[0]),[...X[1]].map(a=>[String(a[0]),a[1].map(String)])],y:[String(Y[0]),[...Y[1]].map(a=>[String(a[0]),a[1].map(String)])],tv:tv.map(String),alpha:moment(X,1).map(String),second:[moment(X,2).map(String),moment(Y,2).map(String)]});
let W=1n;for(const p of [5,7,13])W*=((1n<<BigInt(p))-1n);
const Z=law(W),U=law(105n*W),V=law(5607n*W);
for(let s=1;s<=6;s++){
 const z=moment(Z,s),x=moment(X,s),y=moment(Y,s);
 if(String(moment(U,s))!==String(mul(z,x))||String(moment(V,s))!==String(mul(z,y)))throw Error("coupled clock");
}

let tf=[0n,1n];
for(const x of new Set([...U[1].keys(),...V[1].keys()]))
 tf=add(tf,abs(sub(U[1].get(x)||[0n,1n],V[1].get(x)||[0n,1n])));
if(String(mul(tf,[1n,2n]))!==String(tv)||String(tv)!=="25,66")throw Error("TV lost");
const lcm=(a,b)=>a*b/gcd(a,b);
let S=1n,P=[1n,1n],L=1n;
for(let Y0=2;Y0<=10;Y0++){
 const y=BigInt(Y0);S=lcm(S,(1n<<y)-1n);L=lcm(L,y);
 if(Array.from({length:Y0-2},(_,i)=>i+2).every(p=>Y0%p))
  P=mul(P,[y-1n,y]);
 const Q=law(S);if(Q[0]!==L)throw Error("saturation period");
 const ratios=[1,2,3].map(s=>mul(moment(Q,s),[P[1],P[0]]).map(String));
 if(Y0===10)console.log({saturated:Y0,period:String(L),ratios});
}

```
