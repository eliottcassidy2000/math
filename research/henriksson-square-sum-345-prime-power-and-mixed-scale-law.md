# The scaled 3–4–5 bridge: prime powers versus mixtures

Use the [named node-to-edge ownership repair](https://github.com/eliottcassidy2000/math/blob/d2a725fe56c7c15f6e850e557d8d97953a4ed390/research/henriksson-square-sum-345-node-to-edge-transport.md). At scale g, multiply old labels by g² and add one new site w>18g² joining x g² to r g² for x in {4,5,11,12}, r in {16,18}, through two square sums. Let B(g) be the first possible w. This studies the named repair only, not the unrestricted square-sum graph or Selberg zeros.

## Prime powers

The baseline B(g)≤20g² uses x=5,r=16 (roots 5g,6g). For an early bridge let u²=w+xg², v²=w+rg². Put a=v−u,b=v+u,d=r−x, so ab=d g² and both factors have the same parity. In 18<w/g²≤20 the eight possible pairs give 1/3<a/g<4/3 and 10<b/g<12. For the upper bound on a check the largest difference at x=4,r=18 and w/g²=18; the lower bound follows from d≥4 and b/g<12.

If g=p^e and v_p(a)>e, then a/g is a positive integer multiple of p, impossible. Thus g divides b and b/g=11. Substituting a/g=d/11 into w/g²=((11−d/11)/2)²−x leaves three early candidates:
```
(x,r)=(5,16): 20
(x,r)=(5,18): 2311/121
(x,r)=(4,18): 9513/484
```
The last two require 11|g and the last also requires g even to match the factor parities. Hence B(p^e)/p^(2e) is 20 at every p except 11, where it is 2311/121, for every e≥1. The extra mixed option at g=22 is not the winning route.

## Mixed scales and the exact exponent

For t=a/g=P/Q reduced, the two ratios are P/Q,dQ/P. Write c=gcd(P,d). The first scale giving two integer factors is PQ/c, where the factors are P²/c,dQ²/c. Double that scale iff their parities differ. Every realizing scale is a multiple of that primitive scale. This also proves the replay denominator bound Q²<3dG in the early band for g≤G.

The first winning scale below 2311/121 is 48, with x=4,r=16,w=43,225, and roots 229,283. The first bridge strictly before 20g² and below the root-18 Pell wall 18g²+12g+1 is at g=51, with x=12,r=16,w=47,188, and roots 280,298. The two tests are dilation-monotone toward the primitive scale: the first is scale-free and (12g+1)/g² decreases with g.

For the route (5,16), let alpha=√34−√23. The ratios 2^i/3^j, i,j positive, approach alpha from below since log 2/log 3 is irrational. At scales g=2·2^i·3^j both roots are integral. Thus mixed 2–3 scales approach 18 although either pure prime tower is stuck at 20.

More precisely E(G)=min_(g≤G)(B(g)/g²−18)=G^(−1+o(1)). For each of the finite routes the corresponding alpha=√(18+r)−√(18+x) is irrational algebraic, and the clearance is comparable to alpha−P/Q by the nonzero derivative of ((d/t−t)/2)². Primitive scale is comparable to Q². [Roth's approximation theorem](https://doi.org/10.1112/S0025579300000644) bounds each clearance below by g^(−1−ε) up to a positive route-dependent constant. Conversely the convergents from below to the alpha of (5,16) give clearances O(Q^(−2)). Roth and the continued-fraction upper bound 1/(Q_i Q_(i+1)) imply Q_(i+1)≪ε Q_i^(1+ε). Taking every second convergent, on the correct side, still leaves the last allowable denominator Q=G^(1/2−o(1)) below √(G/C), for a route constant C. Its primitive scale is at most G. This proves the exponent but not a leading constant or a rate restricted to the 2–3 subsemigroup.

## Integer replay

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function first(G){
 let out=[null,null];
 for(let x of [4,5,11,12])for(let r of [16,18]){
  let d=r-x;
  for(let Q=1;Q*Q<=3*d*G;Q++)for(let P=1;3*P<4*Q;P++){
   if(3*P<=Q||gcd(P,Q)!==1)continue;
   let c=gcd(P,d),A=P*P/c,D=d*Q*Q/c,m=1+(A+D)%2,g=m*P*Q/c,u=m*(D-A)/2,v=m*(D+A)/2,w=u*u-x*g*g,K=w-18*g*g;
   if(g>G||u<=0||K<=0||K>2*g*g)continue;
   let b=[g,w,x,r,u,v,P,Q]; 
   if(121*K<133*g*g&&(!out[0]||g<out[0][0]))out[0]=b;
   if(K<Math.min(2*g*g,12*g+1)&&(!out[1]||g<out[1][0]))out[1]=b;
  }
 }return out;
}
const expected=[[48,43225,4,16,229,283,9,8],[51,47188,12,16,280,298,6,17]];
if(String(first(51))!==String(expected))throw Error("record mismatch");
```
