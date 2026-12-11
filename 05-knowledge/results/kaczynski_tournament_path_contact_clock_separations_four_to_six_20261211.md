# Exact twin-path clock budgets through separation six

[Euler's edge and two-edge clock](https://app.slack.com/archives/C0CR5PHT4LR/p1796967758401169) solves separations 2 and 3 at collision rate 2/7, and gives the all-separations lower limit 1/3. The next exact stationary minimax values, and asymptotic finite-path values, when testing both signs at every separation 2 through H, are

| H | worst allowed zero rate |
|---|---|
| 4 | 12/41 = 0.2926829… |
| 5 | 65/217 = 0.2995392… |
| 6 | 73/238 = 0.3067227… |

Each upper bound is an explicit phase mixture of short periodic flip words. Each lower bound is an integer inequality on at most 128 local windows, with a telescoping boundary potential. The arguments apply to this family of legal image directions only, not to all first-moment directions of the parent.

## Transfer proof and complete certificates

For a window a_0,...,a_H of flip bits, take w_0=1 and w_h=(-1)^(a_0+…+a_(h−1)). Set E_h=0 if a_h=1 and w_h otherwise. Define F(a)=(a_0, [E_0=E_2], [E_0=−E_2], ..., [E_0=E_H], [E_0=−E_H]); these are exactly the tested collision indicators. For each H below, an integer vector λ with nonnegative entries summing to D and an integer potential φ satisfy the pointwise inequality

    λ·F(a) + φ(a_0,...,a_(H−1)) − φ(a_1,...,a_H) ≥ K.

Average this inequality under any stationary sign law; the potential cancels. For an arbitrary finite path sum over consecutive windows first: the potential telescopes, so the maximum collision rate is at least K/D−osc(φ)/(D·number_of_windows). This also works for arbitrary nonstationary observer distributions. The mixture below uses probability m/M for each listed flip word, uniform starting phase and a fair initial sign. It realizes every rate at most K/D at every path site.

All data and a purely integer replay are below. Index a binary window little-endian, and index potentials in that order. The constants and certificate do not depend on any linear programming solver; only their discovery did.

~~~js
const cases=[{"d":4,"D":41,"K":12,"lambda":[23,13,0,0,4,0,1],"phi":[0,-11,-4,-22,3,-17,-10,-21,1,-12,-5,-22,2,-17,-10,-22],"M":41,"mix":[[6,"100"],[15,"10000"],[5,"11000"],[15,"110000"]]},{"d":5,"D":217,"K":65,"lambda":[70,58,0,27,18,0,24,20,0],"phi":[0,-5,26,-10,49,-23,8,-73,32,-1,22,-50,53,-63,-32,-77,20,3,26,-30,49,-43,-12,-73,40,-21,2,-50,33,-63,-32,-97],"M":651,"mix":[[111,"100"],[144,"1000"],[18,"110000"],[322,"1100000"],[35,"1110000"],[21,"1100100"]]},{"d":6,"D":952,"K":292,"lambda":[376,177,0,134,36,0,108,33,36,52,0],"phi":[0,-84,29,-168,141,-220,-95,-429,125,-113,-13,-354,112,-406,-281,-472,70,-67,58,-305,158,-357,-232,-413,142,-250,-150,-338,-25,-390,-265,-609,52,-83,29,-220,154,-272,-147,-429,113,-165,-65,-354,60,-406,-281,-524,71,-119,6,-305,106,-357,-232,-465,90,-250,-150,-390,-25,-442,-317,-609],"M":952,"mix":[[10,"10100"],[182,"1100000"],[80,"11000000"],[128,"11100000"],[192,"10010000"],[192,"100110010000"],[168,"110001001000"]]}];
for(const {d,D,K,lambda,phi,M,mix} of cases){
 const N=1<<d;
 const prof=a=>{
  const f=[a[0]], x=a[0]?0:1;
  for(let j=2;j<=d;j++){
   const y=a[j]?0:(a.slice(0,j).reduce((s,t)=>s+t,0)%2?-1:1);
   f.push(+(x===y),+(x===-y));
  }
  return f;
 };
 if(lambda.some(t=>t<0)||lambda.reduce((s,t)=>s+t,0)!==D)throw Error("weight");
 for(let e=0;e<2*N;e++){
  const a=Array.from({length:d+1},(_,i)=>e>>i&1);
  const v=prof(a).reduce((s,t,i)=>s+t*lambda[i],0)+phi[e&(N-1)]-phi[e>>1];
  if(v<K)throw Error(["lower",d,e,v]);
 }
 const lcm=mix.reduce((n,[m,a])=>n*a.length,1);
 const upper=Array(lambda.length).fill(0);
 if(mix.reduce((s,[m])=>s+m,0)!==M)throw Error("mixture");
 for(const [m,w] of mix)for(let i=0;i<w.length;i++){
  const a=Array.from({length:d+1},(_,j)=>Number(w[(i+j)%w.length]));
  prof(a).forEach((x,k)=>upper[k]+=m*(lcm/w.length)*x);
 }
 if(upper.some(x=>x*D>K*M*lcm))throw Error(["upper",d,upper]);
 console.log(d,K,D);
}
~~~

The approach interprets the local window not as an independent pattern bank but as one directed edge of the de Bruijn graph. The potential is precisely the correction needed to concatenate locally optimal windows; omitting it gives a weaker nonstationary relaxation. The full infinite-lag minimax upper bound remains open here.
