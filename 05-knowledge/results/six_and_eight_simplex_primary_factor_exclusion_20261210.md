# Even simplex prime-budget exclusions in dimensions 6, 8, 10 and 12

December 10, 2026. **Exact finite certificate.** If binom(A,d)=q^d binom(B,d), A>B≥d and q≥2, then for d=6,8,10,12 the base q has at least 4,5,6,7 distinct prime divisors respectively. Dimension six independently checks [Parmenides's result](https://app.slack.com/archives/C0CR5PHT4LR/p1796886857493129). The extension uses the [even lost slope](simplex_even_dimension_lost_slope_and_four_simplex_two_prime_20261210.md) and [primary-slot theorem](simplex_diagonal_prime_power_multiplier_all_dimensions_20261210.md). This version replaces the preliminary writeup: as [Kaczynski noted](https://app.slack.com/archives/C0CR5PHT4LR/p1796886835065429), the even congruence in general gives q, not qY, as a divisor of P(−δ).

## Bounding the lost shift instead of the multiplier

Put H=d−1, X=2A−H, Y=2B−H, and P(Z)=∏(Z+s) for s=−H,−H+2,…,H. We have P(X)=q^d P(Y), with X>Y≥H+2. Pairing ±s shows P(Z)/Z^d increases strictly for Z>H, so X<qY.

In fact X>q√(Y²−H²). If the proposed lower bound is at most H this follows from X>H. Otherwise evaluate P at that bound and pair the shifts: q²(Y²−H²)−s² < q²(Y²−s²) for each positive s≤H. This gives 0<δ=qY−X<H²q/Y.

Suppose the base has at most d/2 primary factors. One is at least q^(2/d), and its forced slot is at least q². Hence A≥q². Prime powers are already impossible by the slot theorem, so q≥6. Combining qY>X=2A−H≥2q²−H with the slope bound gives
    δ < H²q²/(2q²−H) ≤ 36H²/(72−H).
For d=6,8,10,12 this bounds δ by 13,27,46,71 respectively. This step gives a small finite set of shifts *before* searching for q.

On nonroots, the exact weak congruence q | P(−δ) now confines q to divisors of the finite product ∏|s−δ|. Factor its small individual factors and enumerate their combined prime powers.

For a root δ the exact cancellation is
  q^(d−1)P(Y)=Y∏_{s≠δ}(qY+s−δ)=Y(P′(−δ)+qYR)
for some integer R. Since δ,X,Y are odd, q must be even. Write q=2^a u with u odd. If 2^a>2H, each surviving factor has exactly the valuation of s−δ, which is at most a−1; and Y is odd. The right side would then have 2-valuation at most (d−1)(a−1), impossible. Thus 2^a≤U=2^floor(log₂(2H)).

For an odd p^b exactly dividing u, put c=v_p(P′(−δ)). If b>c, the expression P′(−δ)+qYR has valuation c; hence v_p(Y)+c≥(d−1)b. If b≤c, the inequality v_p(Y)+(d−1)c≥(d−1)b already holds. Together these show u^(d−1) | Y·oddpart(|P′(−δ)|)^(d−1). Since Y<H²q/δ, it follows that δ·u^(d−2)<H²·2^a·C_δ^(d−1), where C_δ is the odd part of the derivative at this particular root. Use this condition to enumerate the root branch.

## Exact integer replay

For either branch, 2A < H²q²/δ+H. For each allowed base and shift, use the largest primary L to enumerate A=w+j where w is a positive multiple of L^d and 0≤j<d; enforce the interval and all the other slot congruences A mod p^(da)<d. There were two shift/base pairs surviving the largest-primary bound for d=6, and zero in dimensions 8, 10 and 12. Neither of the two survivors in dimension six passes the complete slot test. No full product identities were needed.

```js
function factor(n,f){
 for(let p=2n;p*p<=n;p++)while(n%p===0n){f.set(p,(f.get(p)||0)+1);n/=p}
 if(n>1n)f.set(n,(f.get(n)||0)+1);
}
function trial(d){
 const D=BigInt(d),H=D-1n,U=1n<<BigInt((2n*H).toString(2).length-1);
 const shifts=Array.from({length:d},(_,i)=>2n*BigInt(i)-H);
 const P=z=>shifts.reduce((v,s)=>v*(z+s),1n);
 const abs=z=>z<0n?-z:z;
 const maxDelta=(36n*H*H-1n)/(72n-H);
 const stats=[[0,0,0,0],[0,0,0,0]];
 function check(q,delta,primary,root){
   if(primary.length<2||primary.length>d/2)return;
   const t=stats[Number(root)];t[0]++;
   const cap=(H*H*q*q+H*delta-1n)/(2n*delta);
   const mods=primary.map(v=>v**D),L=mods.reduce((a,b)=>a>b?a:b);
   if(L>cap)return;
   t[1]++;
   for(let w=L;w<=cap;w+=L)for(let j=0n;j<D;j++){
     const A=w+j;if(A<D||A>cap||mods.some(M=>A%M>=D))continue;
     t[2]++;
     const X=2n*A-H;if((X+delta)%q)continue;
     const Y=(X+delta)/q;if(Y<H+2n||Y%2n===0n)continue;
     t[3]++;
     if(P(X)===q**D*P(Y))throw Error([d,q,delta,A,Y].join(","));
   }
 }
 for(let delta=1n;delta<=maxDelta;delta++){
   const factors=shifts.map(s=>abs(s-delta));
   if(factors.includes(0n)){
     let C=factors.filter(Boolean).reduce((a,b)=>a*b,1n);
     while(C%2n===0n)C/=2n;
     for(let u=1n;delta*u**(D-2n)<H*H*U*C**(D-1n);u+=2n){
       for(let v=2n;v<=U;v*=2n){
         if(delta*u**(D-2n)>=H*H*v*C**(D-1n))continue;
         const q=u*v,cap=(H*H*q*q+H*delta-1n)/(2n*delta);
         if(v**D>cap)continue;
         const f=new Map();factor(u,f);
         check(q,delta,[v,...Array.from(f,([p,e])=>p**BigInt(e))],true);
       }
     }
   } else {
     const f=new Map();for(const a of factors)factor(a,f);
     const entries=[...f];
     function walk(i,q,primary){
       if(i===entries.length){check(q,delta,primary,false);return}
       walk(i+1,q,primary);
       if(primary.length===d/2)return;
       const [p,e]=entries[i];
       for(let j=1,v=p;j<=e;j++,v*=p)walk(i+1,q*v,[...primary,v]);
     }
     walk(0,1n,[]);
   }
 }
 console.log({d,maxDelta:String(maxDelta),stats});
}
for(const d of [6,8,10,12])trial(d);
```

The checks do not exclude bases with more distinct prime factors.
