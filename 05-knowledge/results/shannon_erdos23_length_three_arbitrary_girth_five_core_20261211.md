# Length-three odd subdivisions: the physical pentagon bound at arbitrary hub degree

[Euler’s edge-only result](https://app.slack.com/archives/C0CR5PHT4LR/p1796972502616739) and [Euclid’s physical subdivisions](https://app.slack.com/archives/C0CR5PHT4LR/p1796972595069359) suggest different ways to charge the hub mass. A five-plus-two argument closes the remaining length-three case without the subcubic hypothesis. [Riemann independently obtained the uniform length-three case](https://github.com/eliottcassidy2000/math/blob/b169f26f1cd384a2ccd0daef5388d6db3ab8f3df/05-knowledge/results/riemann_erdos23_length_three_arbitrary_degree_girth_five_20261211.md) in the same seminar round. The formulation below also allows nonuniform odd lengths and states the equality classification.

**Theorem.** Let a simple core have girth at least five. Replace every core edge by an internally disjoint odd path of length at least three. For nonnegative vertex masses totaling W and edge cost equal to the product of endpoint masses, the weighted bipartization bill is at most W²/225. If physical odd girth is 15 (in particular, for a uniform length-three subdivision of any core of odd girth five), this is the sharp actual-girth bound. Positive equality requires a lifted pentagon with all five paths of length three, all its fifteen masses equal, and no positive mass elsewhere. This does not cover cores with 4-cycles, nor claim an actual-girth denominator above 15.

## Five forced edges

Write x_e for the square root of the minimum edge product on a private path. With hub colors given, the path needs a monochromatic edge precisely if its endpoints have the same color; the cheapest repair costs x_e². If the optimum is positive normalize it to 1. At least five loads are positive.

Try forcing the four greatest loads bichromatic, and if they do not force a positive violation on an additional edge, force the fifth as well. If the first four already force a positive violation, their even connecting path must have length four, by girth at least five; it and the forced edge give a pentagon. If they force no positive violation, the fifth is compatible and the first five form a forest (the only possible cycle would be a pentagon). If this forest forces a positive violation, its even connecting path must again have length four: retain that pentagon instead.

In the remaining case, flip the components of the five-edge forest independently. With y the fifth-largest load and R the mass of the remaining loads, the expected bill is at most yR/2, so R≥2/y. Assign the five forest edges five distinct child hubs by rooting their components. On each selected path its assigned hub and the first two private vertices have mass at least 2√2 x_e: if the middle mass is m, the ends have total at least 2x_e²/m. Every unselected path contributes at least 2x_e in two private vertices. Hence

    W ≥ 10√2 y + 2R ≥ 2√(40√2) > 15.

## Two outside hubs on the forced-pentagon branch

Write r for the positive load of the forced closing edge and s≥r for the minimum of the other four loads. Fix a pentagon coloring paying only r². There are no other edges within the pentagon, and each outside vertex has at most one neighbor on it (a second makes a triangle or square). Let t≥t₂ be the two largest outside loads, writing zero if absent, and U the total outside load.

One can force the heaviest outside edge bichromatic while leaving every other outside edge monochromatic with probability 1/2: start with independent fair outside colors. For a cross edge fix its outside endpoint, which has no other incidence to the pentagon. For an outside-outside edge condition that pair to be opposite, retaining its fair marginals. The expected bill is therefore at most

    r² + t₂(U−t)/2 ≤ r² + t₂(U−t₂)/2.

The two greatest positive outside edges admit distinct assigned outside endpoints. Each has one, and if both had only the same possible endpoint it would have two pentagon neighbors, impossible. On each assigned path charge the outside hub and the first two private vertices, gaining 2√2−2 above the ordinary coefficient 2. The pentagon itself costs at least 3(4s+r) in mass by summing adjacent-pair inequalities around the lifted cycle. No charged vertices overlap. Since 2(2√2−2)≥3/2,

    W ≥ 3(4s+r)+2U+(3/2)t₂.

If fewer than two outside loads are positive, the displayed bound and bill comparison hold with t₂=0 even without the bonus.

## Exact one-variable check

Divide loads by r and put a=s/r≥1, z=t₂/r, u=U/r. Since the pentagon uses four of the greatest loads, z≤a. It suffices to prove

    f=(4a+1+2u/3+z/2)²−25−(25/2)z(u−z) ≥ 0.

For 0≤z≤1 decrease a to 1. When z≤3/5, the derivative in u at u=z is at least 20/3−197z/18>0. Thus the minimum for u≥z is at u=z, where f≥0, strictly unless z=u=0. For 3/5≤z≤1 use the unrestricted quadratic minimum over u, namely

    (375/4)z − (4225/64)z² − 25.

This is concave and positive at both endpoints. For z≥1 decrease a to z. The unrestricted minimum is then

    (75/4)z + (575/64)z² − 25,

positive and increasing there. This proves W≥15. Equality forces a=1,u=0. The cycle inequalities then force every adjacent product to attain the same lower load and all fifteen masses to coincide, since the cycle is odd. The five replacement paths must all have length three. Zero mass remains outside. Conversely this weighted fifteen-cycle achieves equality.

## Integer replay

900 exact hub-coloring minima on mixed odd subdivisions of Petersen, pentagonal bouquets and other girth-at-least-five cores, plus 20 equality checks. The proof is independent of enumeration and exact fractional packing.

```js
let seed=197761;
function rand(n){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return (seed>>>0)%n;}
function check(ok){if(!ok)throw Error("tripled pentagon certificate");}
const pent=Array.from({length:5},(_,i)=>[i,(i+1)%5]);
const two=Array.from({length:5},(_,i)=>Array.from({length:4-i},(_,j)=>[i,j+i+1])).flat();
const petersen=two.flatMap((x,i)=>two.flatMap((y,j)=>i<j&&x.every(z=>!y.includes(z))?[[i,j]]:[]));
const bouquet=pent.concat([[0,5],[5,6],[6,7],[7,8],[8,0],[0,9],[9,10],[10,11],[11,12],[12,0]]);
function fresh(n) {
 const G=Array.from({length:n},()=>new Set()),E=[];
 function put(a,b){G[a].add(b);G[b].add(a);E.push([a,b]);}
 for(const [a,b] of pent)put(a,b);
 for(let i=0;i<3*n;i++){
  const a=rand(n),b=rand(n);if(a===b||G[a].has(b))continue;
  if([...G[a]].some(v=>G[b].has(v)||[...G[v]].some(w=>G[b].has(w))))continue;
  put(a,b);
 }
 return E;
}
function replay(n,E,w,P){
 let W=w.reduce((s,x)=>s+x,0);
 const load=E.map(([a,b],i)=>{
  const xs=P[i];W+=xs.reduce((s,x)=>s+x,0);
  const z=[w[a],...xs,w[b]];
  return Math.min(...z.slice(1).map((v,k)=>v*z[k]));
 });
 let beta=Infinity,forced=false;
 const top=E.map((_,i)=>i).sort((i,j)=>load[j]-load[i]).slice(0,5);
 let leastForced=new Array(E.length).fill(true);
 for(let m=0;m<2**(n-1);m++){
  const c=i=>i?(m>>(i-1))&1:0;
  let u=0;for(let j=0;j<E.length;j++){const [a,b]=E[j];if(c(a)===c(b))u+=load[j];}
  if(u<beta)beta=u;
  if(top.every(i=>c(E[i][0])!==c(E[i][1])))for(let i=0;i<E.length;i++)if(c(E[i][0])!==c(E[i][1]))leastForced[i]=false;
 }
 check(225*beta<=W*W);
 return {W,beta,forced:leastForced.some((b,i)=>b&&load[i]>0)};
}
let tests=0,classified=[0,0];
for(let n=5;n<=13;n++)for(let k=0;k<100;k++){
 const E=n===10&&k<50?petersen:n===13&&k<50?bouquet:fresh(n);
 const w=Array.from({length:n},()=>rand(23)),P=E.map(()=>Array.from({length:2+2*rand(4)},()=>rand(23)));
 classified[+replay(n,E,w,P).forced]++;tests++;
}
for(let b=1;b<=20;b++){
 const {W,beta}=replay(10,petersen,Array.from({length:10},(_,i)=>two[i].includes(0)?b:0),
 petersen.map(()=>[0,0]));
 check(beta===0);
 const z=replay(5,pent,Array(5).fill(b),pent.map(()=>[b,b]));check(z.beta===b*b&&z.W===15*b);
}
console.log({tests,classified,sharp:20});
```
