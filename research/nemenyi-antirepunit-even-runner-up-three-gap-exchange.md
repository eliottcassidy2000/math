# Exact even-lane runner-up: the three central defects have gaps 1,1,r−5

This closes the even-gap optimization left in the [central runner-up theorem](https://github.com/eliottcassidy2000/math/commit/232dd99bef09b41abe31e878a82137160e54a9fb) for the first-excess antipodal-repunit convolution in radix b>=3. For even length r>=6 the UNIQUE optimal unordered alternating-gap triple between the three central defects is

    {1,1,r−5}.

At r=4 only {0,0,1} exists. The earlier runner-up separation excludes noncentral words and all central words with more than three defects, so this solves the global second-distinct-value location in the even case. In particular r=6 has four named maximizers in the runner-up stratum (repeated gap pattern), whereas r>=8 has 2r. The proof is uniform in radix and width, not the finite replay.

## 1. Normalize the exact marked trace

Use C=binom(2b−1,b), K=binom(2b−1,b−2), L=2b−1,
A=[[0,C,1],[1,C,0],[L,K,0]], u=(-1,1,L)^T, v=(1,0,-1)^T,
g_n=v^T A^n u. Let rho be the Perron root, and put h_n=g_n/rho^n. The companion theorem gives C<rho<C+1 and the representation

    h_n=a−B t^n−E (−s)^n,   B,E>0, 0<t<s<1,
    h_(2j) strictly increasing to a>0;
    h_(2j+1) strictly decreasing to a.

For b>=4 all h_n with n>=1 are positive; for b=3 h_0=−6,h_2<0 and all other h_n are positive. In general h_0=−(L+1). This is the exact resolvent calculation from the earlier theorem, not an independent-error model.

Write n=r−2 (even), and set F(i)=h_i h_(n−i). The exact normalized three-gap objective, omitting the constant U−3g_(r−1), is

    G(i,j,k)=F(i)+F(j)+F(k)−h_i h_j h_k/rho,
    i+j+k=n−1.

Every triple is either all odd or one odd and two even.

## 2. Uniform decay of odd differences

For odd i>=1, d_i=h_i−h_(i+2)>0. The resolvent expression gives d_(i+2)/d_i decreasing with i: write R_i=(B/E)(t/s)^i(1−t²)/(1−s²), then d_(i+2)/d_i=s²+(s²−t²)R_i/(1−R_i), and R_i<1 decreases.

We show d_(i+2)<d_i/16 in every radix. For b>=6, C>=8b² (base 6 and the successive central-binomial ratio prove it). The exact g_1,g_2,g_3 formulas of the companion theorem give
    h_1 <= 3/(b+1),    a>=h_2 >=1/(b+1),
    d_1 >= C²(6b−10)/(C+1)^3.
For the second inequality use g_2 >= 2C²/(b+1)−2b C−4b² and rho<C+1. For the third, the displayed recurrence identity
g_3−C²g_1=−C²(3L+1)+2CK+(C+L)g_1−K(L+1)
and g_1<=3C, K<=C, L<=C give the bound. The negative root of the unscaled characteristic cubic lies in (−b,0) by substitution at −b and zero, hence s<b/C. Also E<=a+L+1<=2b+1 from h_0. It follows that
    d_3 <= E s³ <=(2b+1)b³/C³,
    d_3/d_1 <= 2b³/C² <=1/(32b)<1/16.
The factor2 uses (2b+1)/(6b−10)<1 and (1+1/C)^3<2.

The remaining three radices can be checked with short rational brackets. For b3 use 10.99<rho<11; for b4,5 use C<rho<C+1. The recurrence gives these conservative strict bounds:
|b|upper h_1|upper h_3|upper h_5|lower a|lower positive even bound used|upper d_3/d_1|
|---:|---:|---:|---:|---:|---:|---:|
|3|1.365|.147|.079|.056|h_4>.056|.057|
|4|.800|.230|.240|.150|h_2>.150|.042|
|5|.477|.270|.280|.250|h_2>.250|.032|

At b3 also |h_2|<.249. The d-ratio bounds use the lower d_1 and upper d_3 from the bracket, not floating roots; the exact rational replay below checks them. All satisfy the inequalities needed below. In particular throughout:
- a − h_1 h_3/rho − h_5/16 − h_1/256 >0;
- for b>=4, h_2>h_1²/rho, hence a>h_1²/rho as well;
- at b3, h_4>h_1 h_3/rho and a>h_3(h_1+|h_2|)/rho.
These follow immediately from the table; for b>=6 the first follows by h_1/a<=3, h_3,h_5<=h_1 and rho>=C, and the second by the h_2 and h_1 bounds.

## 3. All-odd triples: a genuine exchange with the cubic loss

Suppose an all-odd triple has a gap i>=3 which is not the chosen largest gap k (so i<=k). Replace (i,j,k) by (i−2,j,k+2). Let delta=d_(i−2), epsilon=d_k. Then epsilon<=delta/16 and d_(j+k+1)<=epsilon/16<=delta/256. Also h_k<=h_3. Direct expansion of the objective, using n−i=j+k+1 and n−k=i+j+1, gives the lower bound

    ΔG >= delta [a−h_1 h_3/rho] − epsilon h_5 − d_(j+k+1)h_1
        >= delta [a−h_1 h_3/rho−h_5/16−h_1/256] >0.

In detail the increase in F(i) is delta h_(j+k+1)−(h_i+delta)d_(j+k+1); the increase in F(k) is at least −epsilon h_(j+i+1) (discard its nonnegative other term). The triple penalty increase is at most delta h_j h_k/rho, since its second multiplicand decreases. Finally j+i+1>=5. This proves the displayed inequality without estimating the cubic term independently by its absolute maximum.

Apply this exchange repeatedly to reduce both smaller gaps to one. All-odd triples therefore have their unique optimum at {1,1,n−3}.

## 4. Mixed parity triples are strictly improvable

Write i,j even, k odd. First consider i,j positive and h_i,h_j positive. Replace them by i−1,j+1, preserving sum. Each becomes odd, so its h strictly increases from <=a to >=a; its complementary h also increases from <=a to >=a. Thus its F gain is at least a times its h increase. The total product increase h_i'h_j'−h_ih_j is at most h_1 times the sum of the two increases; multiplying by h_k/rho, the net gain is positive for b>=4 by a>h_1²/rho. At b3 when i,j>=4, the new gaps are >=3 and the two coefficients in that product expansion are <=h_3, so a>h_1h_3/rho suffices.

Now suppose i=0, j>=2 and b>=4. Replace by 1,j−1. Let δ=h_1−h_0 and η=h_(j−1)−h_j, both positive. The two F gains are at least h_2 δ and aη: the first follows from h_n>=h_2 and h_(n−1)>=a; the second follows as above. The product increase is h_j δ + h_1η, with h_j<=a. Thus the net gain is at least δ(h_2−h_1a/rho)+η(a−h_1²/rho)>0.

At b3, i=0 and j>=4, the first F gain is at least h_4δ; the second is positive. Expand the triple change as h_(j−1)δ+h_0η<=h_3δ because h_0<0. The inequality h_4>h_1h_3/rho finishes this case.

The remaining b3 exceptions are precisely those with gap2 (the only negative even besides zero):
- (2,2,k) → (1,3,k): here n>=6 so F(2)<0. Pair gain exceeds h_1 a; product loss is at most h_1²h_3/rho, smaller.
- (2,j,k), j>=4 → (1,j+1,k): F(2)<0 and pair gain exceeds h_1 a. Product loss is at most h_1 h_3(h_1+|h_2|)/rho; the small-radix bound makes it smaller.
- (0,2,k) → (1,1,k): pair gain is at least 2h_1 a+6h_4−h_2²; product loss at most h_1³/rho. The table gives a strict gap.
All three are valid at the smallest possible n; for the last F(2)<=h_2² at n=4 and is negative thereafter.

Finally if both even gaps are zero, k=n−1>=3 (r>=6), replace (0,0,k) by (1,1,k−2). Since F(k)=F(1) and F(k−2)=F(3)>0, pair gain exceeds 2|h_0|h_n. Product loss is at most h_1³/rho, strictly smaller by h_n>=h_2>h_1²/rho and 2|h_0|>h_1 for b>=4, or directly by the b3 table and h_n>=h_4.

This exhausts the mixed parity possibilities. Together with the all-odd exchange it proves the announced optimum. All exchanges are strict except choosing among rotations or permutation of the same unordered gap triple.

## 5. Verification and orbit count

For r=6 the pattern D A D A D A has period two, giving two rotations times two seed bits =4 named central words. For r>=8 a unique long gap pins the rotation and the 2 choices of initial bit give 2r words; for r=4 the only triple already specified gives 8. The second distinct fiber value is obtained by substituting this triple into the exact rank-one trace from the source theorem.

Independent integer replay: 13 radices b=3..15, all even r=4..120, all unordered triples, 767 radix-width cases of exact g-score (with all unordered triples at each); every optimum was unique as an unordered triple. The structural proof is not conditional on the test.

```js
function seq(b,N){
 let C=1n;for(let j=1;j<=b;j++)C=C*BigInt(2*b-j)/BigInt(j);
 let L=BigInt(2*b-1),K=C*BigInt(b-1)/BigInt(b+1),g=[],u=[-1n,1n,L];
 for(let n=0;n<=N;n++){g.push(u[0]-u[2]);u=[C*u[1]+u[2],u[0]+C*u[1],L*u[0]+K*u[1]]}
 return {g,C,L,K}
}
for(let b=3;b<=15;b++){let {g}=seq(b,120);
 for(let r=4;r<=120;r+=2){let n=r-2,best=null,bs=[];
  for(let i=0;i<=r-3;i++)for(let j=i;j<=r-3-i-j;j++){let k=r-3-i-j;
   let z=g[i]*g[n-i]+g[j]*g[n-j]+g[k]*g[n-k]-g[i]*g[j]*g[k];
   if(best===null||z>best){best=z;bs=[[i,j,k]]}else if(z===best)bs.push([i,j,k]);
  }
  if(bs.length!==1||bs[0].join(",")!==(r===4?"0,0,1":"1,1,"+(r-5)))throw Error(b+":"+r);
 }
}
```

Prior archive mechanisms: [June three-distance antipodal closure-gap geometry](https://github.com/eliottcassidy2000/math/commit/a68ca8da61af9f7c7d7cc34a228137b1f2120c7e), [Russell-cylinder rank-one stable debt](https://github.com/eliottcassidy2000/math/commit/0a1ca660afc66214f16e1cdccd5698d7bcde11ff), [near-AP single-defect wall-transfer certificate](https://github.com/eliottcassidy2000/math/commit/cf428d0b97dd85fe255eb92a7b1f08c0e2edb051). The exact alternation contraction handles the rank-one cubic penalty, just as the old wall transfer retained the actual slack. The result concerns the first-excess antipodal fiber, not a pi approximation.

## Rational check of the three small radices

The following was run after the integer gap replay; it uses only rational cross-products and the indicated root brackets.

```js
const f=(n,d=1n)=>[BigInt(n),BigInt(d)],a=(x,y)=>[x[0]*y[1]+x[1]*y[0],x[1]*y[1]],s=(x,y)=>a(x,[-y[0],y[1]]),m=(x,y)=>[x[0]*y[0],x[1]*y[1]],d=(x,y)=>[x[0]*y[1],x[1]*y[0]],gt=(x,y)=>x[0]*y[1]>y[0]*x[1],pw=(x,n)=>[x[0]**BigInt(n),x[1]**BigInt(n)];
for(let b=3;b<=5;b++){
 let {g,C,L,K}=seq(b,5),lo=b===3?f(1099,100):f(C),hi=f(C+1n);
 let hl=i=>d(f(g[i]),pw(hi,i)),hu=i=>d(f(g[i]),pw(lo,i));
 let poly=x=>s(a(s(pw(x,3),m(f(C),pw(x,2))),f(C*L-K)),m(f(C+L),x));
 if(!gt(f(0),poly(lo))||!gt(poly(hi),f(0)))throw Error("root");
 if(!gt(s(hl(1),hu(3)),m(f(16),s(hu(3),hl(5)))))throw Error("decay");
 let ell=hl(b===3?4:2),h1=hu(1),h3=hu(3),h5=hu(5);
 if(!gt(ell,a(a(d(m(h1,h3),lo),d(h5,f(16))),d(h1,f(256)))))throw Error("odd exchange");
 if(b>=4){if(!gt(ell,d(m(h1,h1),lo)))throw Error("mixed positive")}
 else{
  let neg2=d(f(-g[2]),pw(lo,2)),h0=f(-g[0]);
  if(!gt(ell,d(m(h3,a(h1,neg2)),lo)))throw Error("negative two");
  if(!gt(s(a(m(f(2),m(hl(1),ell)),m(h0,ell)),m(neg2,neg2)),d(pw(h1,3),lo)))throw Error("zero-two");
  if(!gt(m(f(2),m(h0,ell)),d(pw(h1,3),lo)))throw Error("two zeros");
 }
}
```
