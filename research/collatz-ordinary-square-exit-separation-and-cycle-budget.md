# Ordinary Collatz square-sum exits are four steps apart and cost twelve counted moves

A marked edge is an actual odd-to-odd step x→y of ordinary positive Collatz such that x+y is a square. Unlike the [alternating-sign construction](https://github.com/eliottcassidy2000/abstract-structures/blob/b9ffe5355ef744a39634580891de53b15f1e1e55/abstract-concepts/collatz-alternating-square-sum-root-valuation-chain.md), ordinary +1 marks must be at least four odd steps apart. This is sharp over genuine trajectories. The stronger move budget is **12m≤k+h** for m marks in any cycle with k odd steps and h halvings. On [Banthia's ratio bound](https://github.com/anotb/collatz-density/blob/main/cycles/README.md), using its stated inputs, this puts the marked fraction below 21.55%, without excluding any unmarked cycle.

## Exact gate equation

A [square exit](https://github.com/eliottcassidy2000/math/blob/4beb95933332c48ebd373a46af965ae887bd625e/research/collatz-square-sum-all-exponents-signed-ternary-mark.md) has even halving exponent a and even root t, and satisfies x=(At²−1)/(A+3), y=(3t²+1)/(A+3), A=2^a. Its landing is 1 mod 3, unlike any possible next marked source (0 or 2). Thus consecutive marks are impossible. If there is an intervening odd step then the second marked source is nonzero modulo 3, so it is 2 and the next root is a multiple of three. The first root also has to be a multiple of three if its source has an odd predecessor; to avoid that hypothesis in the short-gap tests, leave the first root unrestricted mod 3.

For s intervening odd steps fold their affine words into (3^s y+J)/Q by the recursion J←3J+Q, Q←2^b Q. Let C=2^c be the second marked factor and u its root. The exact co-root condition is

    Q(A+3) C u² − 3^(s+1)(C+3)t²
      = [3^s+J(A+3)](C+3)+Q(A+3).

The final intervening exponent is odd since its image is 2 modulo 3. At spacing two, modulus 64 permits only b=1 and c=2, and the right-hand side modulo 9 is then 48, impossible. At spacing three on modulus 64 there is no column, even allowing all possible even t,u. For spacing four, the only chronological exponent lists up to seven total halvings (excluding the next marked edge) are (2,1,1,1), (2,1,1,3), (2,1,2,1), (2,2,1,1), (4,1,1,1). Modulo 256 only (2,1,1,3) survives with c=2, and the right side is nonzero modulo 9 in that column. Hence each gap of four costs at least eight halvings. At spacing five, the only way to keep the ordinary move cost below twelve would be (2,1,1,1,1), which fails mod 256 for all c. Every longer spacing already costs at least thirteen ordinary moves (g odd steps plus at least g+1 halvings). Summing the marked disjoint segments proves the bound.

```js
function p2(e,m){let a=1;for(let j=0;j<e;j++)a=2*a%m;return a;}
function test(a,mid,c,M,step){
 const A=p2(a,M),C=p2(c,M);let Q=1,J=0,p=1;
 for(const b of mid){J=(3*J+Q)%M;Q=Q*p2(b,M)%M;p=3*p%M;}
 const R=((p+J*(A+3))*(C+3)+Q*(A+3))%M,seen=new Set();
 for(let u=0;u<M;u+=step)seen.add(Q*(A+3)*C*u*u%M);
 for(let t=0;t<M;t+=step)if(seen.has((R+3*p*(C+3)*t*t)%M))return true;
 return false;
}
for(const a of [2,4,6])for(const c of [2,4,6]){
 for(const b of [1,3,5,7])if(test(a,[b],c,64,2)&&
   (b!==1||c!==2||test(a,[b],c,9,3)))throw Error("gap two");
 for(const b of [1,2,3,4,5,6])for(const d of [1,3,5,7])
   if(test(a,[b,d],c,64,2))throw Error("gap three");
}
for(const [a,mid] of [[2,[1,1,1]],[2,[1,1,3]],[2,[1,2,1]],
                         [2,[2,1,1]],[4,[1,1,1]],[2,[1,1,1,1]]])
 for(const c of [2,4,6,8])if(test(a,mid,c,256,2)&&
   (!(a===2&&mid.join()==="1,1,3"&&c===2)||test(a,mid,c,9,3)))
   throw Error("low budget");
```

Exponent representatives in the even columns are exact because the powers vanish modulo the indicated dyadic modulus once the exponent reaches its valuation. In the mod-9 checks the factor 3^(s+1) kills the t term regardless of the first root, and the second root is divisible by three, so restricting both root variables to multiples of three in that check is harmless.

## Sharp local spacing and Pell continuation

The genuine odd itinerary starts 10,672,725→125,071→187,607→281,411→422,117→79,147. The first and last edges have roots 3286 and 708 and the valuation word is (8,1,1,1,4). For this word the co-root condition is 33152u²−1539t²=96084. Set X=1539t,Y=72u; this is X²−9842Y²=−1539·96084. Multiply by a positive power of a norm-one Pell unit acting as the identity modulo a common multiple of 1539·259·16 and 72·19·2. This preserves root parity and integrality, and y≡−1 mod16 ensures all three intervening one-halving steps are exact. The square-exit roots are thus preserved as marked variables, not compared after projecting the itinerary to a residue table. Counts such as the [prior 485 exit family](https://github.com/eliottcassidy2000/math/blob/2398e5667d38eb7610a89113423e2b7c8242c5e3/research/collatz-485-square-sum-edge-return-91.md) supply complementary individual targets, not the second ordinary +1 mark.
