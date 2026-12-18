# Thirteen counted moves per ordinary Collatz square mark

This sharpens [Euler's twelve-move square-exit budget](https://github.com/eliottcassidy2000/math/commit/9fd6a463704c6ca5050323c1bc6f3900e6352133). Let m be the number of actual square-sum odd-to-odd edges in a nontrivial positive ordinary Collatz cycle, k its odd-site count, h its halving count. Then

    k+h ≥ 13m.

More precisely, if n_12 is the number of intermark segments of ordinary length 12, then k+h≥13m+13n_12. On [Banthia's stated cycle inputs](https://github.com/anotb/collatz-density/blob/main/cycles/README.md), the square-mark fraction is therefore below 19.885% of odd sites, versus 21.55% from the twelve-budget. This constrains labels on a hypothetical cycle, not its existence or ordinary period.

## The only cheap shape and its deferred cost

Keep Euler's separation and lower bound of 12 per segment. A segment of exactly 12 moves has four or five odd steps, since the first valuation is even and ≥2 and every other valuation is ≥1. Require the final intervening valuation to be odd: the next marked source on a cycle is nonzero mod 3 and its square gate forces that source to be 2 mod 3. A modular test at 4096 leaves just the chronological word (2,1,2,3). The replay below checks all 12-move possibilities and all even next exponents (use a single zero-power representative for c≥12).

The surviving word maps x to x'=(81x+119)/256. If the first marked root is t then x=(4t²−1)/7 and x'=(81t²+188)/448. If the next marked root is u and C=2^c for its even halving exponent c, its square equation becomes

    448 C u² - 81(C+3)t² = 448+188(C+3).

On a cycle u is divisible by 3. Testing mod 81 eliminates every c=4,6,...,18. For c=2 the equation reduces to

    (16u-9t)(16u+9t)=252.

All positive factor pairs of 252 fail to produce *both* positive integer roots (even before imposing evenness or divisibility by three). Therefore any 12-move segment is followed by a mark of exponent c≥20. The following segment has at least four odd steps, hence at least c+3 halvings; its ordinary cost is ≥27. The pairs consisting of a 12-segment and its successor are disjoint, since no successor has cost 12. Their total cost is at least 39, a surplus of 13 over twice the target 13. Every unpaired segment costs ≥13. If there is exactly one mark it cannot give a cost-12 loop, because its successor mark would be itself and would have exponent both 2 and ≥20. This proves the claimed inequality.

## Exact small-residue replay

    function pw(e,m){let x=1;while(e-->0)x=2*x%m;return x;}
    function comp(n,k){if(!k)return n===0?[[]]:[];const z=[];
      for(let x=1;x<=n-k+1;x++)for(const q of comp(n-x,k-1))z.push([x,...q]);
      return z;}
    function local(a,w,c,m,step){
      const A=pw(a,m),C=pw(c,m);let J=0,Q=1,P=1;
      for(const b of w){J=(3*J+Q)%m;Q=Q*pw(b,m)%m;P=3*P%m;}
      const K=((P+J*(A+3))*(C+3)+Q*(A+3))%m;
      const V=Q*(A+3)*C%m,W=3*P*(C+3)%m;
      const S=new Set();
      for(let u=0;u<m;u+=step)S.add(V*u*u%m);
      for(let t=0;t<m;t+=step)if(S.has((K+W*t*t)%m))return true;
      return false;
    }
    let keep=new Set();
    for(const g of [4,5])for(let a=2;a<=12-2*g+1;a+=2)
      for(const w of comp(12-g-a,g-1))if(w.at(-1)&1)
        for(const c of [2,4,6,8,10,12])if(local(a,w,c,4096,2))
          keep.add([a,...w].join(","));
    if(String([...keep])!=="2,1,2,3")throw Error("dyadic shape");
    for(let c=4;c<=18;c+=2)if(local(2,[1,2,3],c,81,3))throw Error(c);
    for(let d=1;d*d<=252;d++)if(252%d===0){
      const e=252/d;if((e+d)%32===0&&(e-d)%18===0&&e>d)throw Error(d);
    }

The operation is a deferred marked cost: a low-cost segment hides the penalty in the following *incoming* mark, so averaging segments as independent opportunities misses the gain. It is analogous to keeping the [square-sum switch's named port](https://github.com/eliottcassidy2000/math/commit/e2ee47edbbb33ae3dc9b11039c2fa3e0d8723194) and the [Collatz ranked boundary](https://github.com/eliottcassidy2000/math/commit/47dfc34c1dbf8b623f5ab38190f01d692077835b), rather than storing either local cost without the transport that couples them.
