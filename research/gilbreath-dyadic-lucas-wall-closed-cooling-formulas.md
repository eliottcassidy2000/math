# A dyadic Pascal wall gives closed cooling rates and launch counts

[Littlewood's periodic cooling theorem](https://github.com/eliottcassidy2000/math/commit/18d874e00b108060427c7f2963ebd0f912a3b2c3) reduces the sharp large-height slope to the thinnest compatible binary driver. [Hardy's min-plus optimizer](https://github.com/eliottcassidy2000/math/commit/625c2d541741852f639a6ec71d98d3caf4d6640f) computes all driver weights and exact single-launch deadlines for any periodic shape. Here are closed formulas and a literal interpretation of the two halves for a particular family: a periodic wall that is a translate of one binary Pascal row. This does not assert a binary wall on actual prime data.

## The weight is one binary digit count

Use D=I+E on time, E the forward shift, and index the driver by depth j from the wall (column j+1 in the cooling convention). Let P be a power of two and let the wall on a period P be a translate of the coefficients of u^a, 0≤a<P and u=1+x. Encode a time tape with coefficient of x^(-t) at time t, so D becomes multiplication by u. Let m=P−a and take a power of two L≥max(P,m+j). On period L, repetition multiplies the P-cell polynomial by u^(L−P). The driver equation is therefore
```
    u^j y ≡ x^(-θ) u^(L−m)  (mod u^L).
```
Every one-sided driver really is L-periodic: the wall is annihilated by D^m, so D^(m+j)y=0 and D^L=I+E^L. In particular the cyclic test does not lose an initial boundary condition.

Removing the phase by a cyclic shift leaves the congruence y≡u^e mod u^R, with e=L−m−j and R=L−j. The minimum weight is w(e)=2^popcount(e), attained by y=u^e. The lower bound is the classical [weight-retaining property of Massey, Costello and Justesen](https://orbit.dtu.dk/en/publications/polynomial-weights-and-code-constructions/); for this binary setting a two-half proof is enough. Split y=A+x^B Bpart at L=2B. If the exact u-valuation e is below B, the folded half A+Bpart has valuation e, and its weight lower-bounds the original. If e≥B, the two halves are identical and repetition doubles the weight from valuation e−B. Lucas gives the matching weight for u^e. Dividing by L,
```
    minimum driver density at depth j = 2^(−popcount(m+j−1)).
```
The dyadic complement L−1−e explains the sign of the digit count. The minimum in a width-d corridor is obtained by taking the largest popcount in [m−1,m+d−2].

For one pulse per period, m=P. Put r=floor(log2(P+d−1)). The sharp slope is exactly 2^r, and the earliest minimizing column is 2^r−P+1. Indeed the smallest number with r ones is 2^r−1 and it lies in the interval. At P=4,d=129 the slope is 128 at column 125, recovering Hardy's computation without a scan.

## Count the optimal launches

For the unshifted congruence y≡u^e mod u^R, denote the number of minimum-weight solutions by N(L,e,R). At L=1 it is one. For L=2B the following cases are exhaustive.

1. If R≤B, fold to A+Bpart. Each 1 of an optimal folded tape can be lifted in exactly two ways, and each zero must have both entries zero. Thus N(L,e,R)=2^w(e) N(B,e,R).
2. If e≥B, the two halves must agree, so N(L,e,R)=N(B,e−B,R−B).
3. If e<B<R, the folded tape is fixed at u^e. Write y=u^e+u^B Bpart. Minimum weight requires that Bpart be supported among the submasks of e, and the congruence is Bpart≡0 mod u^(R−B). On those submask coordinates the change between x and u bases is triangular with diagonal one and stays within the same index set, by Lucas. Therefore
```
    N(L,e,R) = 2^#{k : k is a submask of e and k ≥ R−B}.
```
The final submask count can be calculated by comparing binary digits from highest to lowest. The result counts complete drivers, equivalently the j initial inner-column bits (an order-j monic recurrence gives a unique trajectory from them). In the width-129 impulse example there are exactly 32 optimal launches for the driver at column 125, independently of the wall's phase.

## Exact finite deadline at the first column that admits one pulse per longer period

For an impulse wall with occupied time θ∈[0,P−1], take j=L−P, L a power of two ≥P. The only weight-one drivers have their pulse at times congruent to θ mod P, so the latest first pulse is at θ+L−P. This gives L/P weight-one launches. Starting a single tall column at height M≥2 with these j inner columns binary, the exact **latest** time it first becomes binary is
```
    (M−1)L−P+θ+1
```
updates, with updates numbered from time zero before the first wall bit acts. For one needed subtraction, the recurrence D^j y(θ)=1 forces a nonzero y value in [θ,θ+j], so no possibly denser driver can be slower. For k=M−1≥2, a driver with at least two ones per period pays k ticks within ceil(k/2)L≤(k−1)L updates. The last phase of the one-pulse driver pays strictly later than that and attains the bound. This exact deadline concerns one tall launch, not an arbitrary nonbinary corridor start.

## What the fold keeps

The [wall travel-time atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-wall-phase-and-cooling-travel-time.md) keeps geometric arrival separate from arithmetic phase. The [opposite-diagonal atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/diagonal-rank-and-curried-first-arrival.md) keeps the signed height, not just the pattern, and the [periodic clock factorization](https://github.com/eliottcassidy2000/math/commit/e114ab28ec5c4c70dddf5e03541a84cd2d6c84f3) prevents the least period from standing in for the number of odd ticks. Here the gluing mark is the first power of u that survives, with a phase needed for the finite deadline. Neither the one-pulse model nor nonperiodicity of an actual prime parity signal supplies a uniformly cooling prime wall. No implication for Collatz or unrestricted Gilbreath is claimed.

## Replay

The code tests all 43,435 inner launches in 765 small wall/depth/phase cases and 204 exact finite deadlines.

```js

function pop(x){let z=0;for(;x;x&=x-1)z++;return z;}
function pow2(n){let a=1;while(a<n)a*=2;return a;}
function mult(L,e,R){
 if(L===1)return 1n;
 const B=L/2;
 if(R<=B)return mult(B,e,R)<<BigInt(1<<pop(e));
 if(e>=B)return mult(B,e-B,R-B);
 let f=0;for(let k=e;;k=(k-1)&e){f+=+(k>=R-B);if(!k)break;}return 1n<<BigInt(f);
}
let cases=0,launches=0,deadlines=0;
for(const P of [1,2,4,8])for(let u=0;u<P;u++)for(let j=0;j<=8;j++){
 const m=P-u,L=pow2(Math.max(P,m+j)),e=L-m-j,R=L-j,z=1<<pop(e);
 for(let phase=0;phase<P;phase++){
  const b=Array.from({length:P},(_,t)=>{const k=(phase-t+P)%P;return +((k&u)===k);});
  let w=Infinity,c=0n;const late=Array(7).fill(0);
  for(let q=0;q<1<<j;q++){
   const v=Array.from({length:j},(_,i)=>q>>i&1), a=[];
   for(let t=0;t<L;t++){
    const h=b[t%P];a.push(j?v[j-1]:h);
    for(let i=j-1;i>=0;i--)v[i]^=i?v[i-1]:h;
   }
   const weight=a.reduce((v,w)=>v+w,0);
   if(!weight)throw Error("nonzero wall lost");
   if(weight<w){w=weight;c=1n;}else if(weight===w)c++;
   if(!u&&j===L-P){
    let h=0;
    for(let t=0;h<6;t++)if(a[t%L]){h++;late[h]=Math.max(late[h],t+1);}
   }
   launches++;
  }
  if(w!==z||c!==mult(L,e,R))throw Error([P,u,j,phase,w,z,c,mult(L,e,R)].join());
  if(!u&&j===L-P)for(let h=1;h<=6;h++){
   if(late[h]!==h*L-P+phase+1)throw Error("deadline");deadlines++;
  }
  cases++;
 }
}

```
