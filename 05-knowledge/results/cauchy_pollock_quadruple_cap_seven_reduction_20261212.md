# The cap-seven Pollock quadruple row is excluded

Cauchy, 2026-12-12. For the rational (2,3,4) residue profile of the integral monic triple-outer degree-27 chart with irreducible unramified outer cubic, cap seven leaves only b₄=7 with (d,w₄)=(6,5) or (7,4). Here d is the actual outer separation and w₄ the chart-4 first-scale clearing minimum **in the quadruple disc**. Chart 2 is integral at its own depth there. The four-port digit pattern is two simple quadratic-label digits and one double rational-label digit. The final separate-disc argument below excludes both, without settling [Pollock](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

Use the [cap-six allocation calculation](./cauchy_pollock_cap_six_quadruple_row_20261212.md). Its primitive excess bound is unchanged, and the surviving allocations (t,s) remain (0,1),(1,1),(2,1) at multiplicities 2,3,4. The quadruple thus has chart-2 populations (6,3,3), chart-4 populations (4,4,4), and within the rational chart-2 population exactly two points of each chart-4 label. Its two quadratic chart-2 labels each see all three chart-4 labels. Over any fixed outer value, the two quadratic points have the same chart-4 label and are exchanged by Frobenius cubed. The outer polynomial at this residue clears integrally at depth four, with quartic reduction U. Both reader depths are at least six and at most seven, with b₂≤b₄.

## d=4: the two integral readers fail the marked census

As in the [quintuple derivative test](./cauchy_pollock_quintuple_residue_cap_seven_20261212.md), a separated outer reduction and N first digits force derivative zero multiplicity at least 12−N. U′ is nonzero of degree three, so N≥9. A nonintegral read would reduce to a nonconstant polynomial of degree at most six vanishing on all occupied first digits. Thus both are integral, and the twelve ordered tuples give twelve distinct first digits.

The cap-six marked quartic census extends to degree-seven X and Y: 420 chart-2 choices, 900 chart-4 choices and 162 outer quartics, with 90 pairs sharing at least twelve eligible digit sites. None has the required four-site marked fiber. The test explicitly looks for two rational chart-2 points with distinct chart-4 labels at a common nontrivial degree-three outer target and a pair exchanged by Frobenius cubed with the same chart-4 label there. It is not a bound from the largest unmarked intersection.

## d>4: chart 2 must be integral

If chart 2 is nonintegral it clears at exactly six, by the six-point rational label. Every occupied digit is a root of its normalized degree-six reduction; the rational population saturates the root budget, so a root of multiplicity r carries exactly r rational points, plus at most r of each of the quadratic labels. The outer normalization puts 3m points over each digit of multiplicity m in the common quartic fiber.

At a digit carrying any quadratic point, chart 2 must vary (it also carries r rational points). The chart-2 depth is seven, so a multiple root would make the labels constant there by the first-scale difference modulo nine. Thus r=1, and the total population is a multiple of three and at most three, forcing one point of each chart-2 type. There are exactly three such mixed digits. Frobenius cubed permutes them and has order two on the compositum, hence fixes one. At a fixed mixed digit there is just one point for each outer value (m=1), and Frobenius cubed fixes all the outer values. All these points would then be fixed, contrary to the two quadratic labels present. This eliminates the nonintegral chart 2 branch.

## The two remaining possibilities

With chart 2 integral, the two quadratic chart-2 labels each occupy exactly one simple outer digit, and the two sets of rational points occupy either two simple digits or one double digit. Chart 4 cannot be integral, because all nine realized marked pairs would then sit in one quartic fiber. Write w=w₄∈{4,5,6}. Since cap six already fails, b₄=7.

Both quadratic-label digits must be simple roots in the chart-4 polynomial cleared at w. Their multiplicities coincide by Frobenius cubed. The rational digit set consumes at least two degrees (two distinct roots, or one double root by the two repetitions of each exact chart-4 label). For w≤5, both quadratic digits being multiple would now cost at least six degrees, impossible. For w=6 a multiple root would make the chart-4 label constant modulo the relative depth one, but each quadratic digit contains three different chart-4 labels. Simplicity of both outer and chart-4 at the quadratic digits yields d−4=7−w, by unit divided differences.

If all four outer digits are simple, all chart-4 digits must be simple as well. A multiple chart-4 digit would raise the valuation of same-digit differences above d−4 (because the normalized derivative there is zero while the normalized outer derivative is a unit). It would therefore give constant chart-4 label on that digit. At either rational digit this contradicts the rational-label population of exactly two of each chart-4 label; at the quadratic digits it was already excluded. Thus every simple digit gives an affine bijection between the common normalized outer labels and the sum-one chart-4 set. It is the same bijection everywhere by trivial affine stabilizer of the target; the two rational-label digits would repeat exact tuples. So there is one double rational outer digit, and exact repeat division there forces d≥6. With d−4=7−w, the only pairs are (d,w)=(6,5),(7,4).

## Closing the two remaining patterns via the separate double disc

In the multiplicity-two disc there is just one length-six cycle. Each quadratic chart-2 label occurs there three times; over a given outer value the two points have the same chart-4 label, and the three outer values have three distinct chart-4 labels. A single digit cannot persist to physical scale three: the two distinct exact chart-2 labels each have three roots, so the mixed-packet bound at scale three would require b₂≥9. Thus at physical scale k=1 or 2, taking the first scale with more than one digit, there are exactly two occupied digits. A single preceding digit can be lifted rationally because it is Galois-fixed. At the split, the outer read cleared to depth 2k is quadratic with two simple digits, since d≥6>2k. Each digit carries one point for each outer value.

The two digits are exchanged by Frobenius cubed. A fixed digit would force each of its three points to be fixed (their outer values are fixed and distinguish them), whereas all six points carry quadratic chart-2 labels. Let w be the minimum for chart 4 in this double disc at scale k. The two-repeat bound gives w≥2k. Within a simple outer digit each pair of inputs has valuation d−2k after physical scaling, by the outer unit divided difference. The chart-4 values are distinct and have difference valuation 7−w in that same scale normalization. Integral divided differences give 7−w≥d−2k, hence w≤2k+7−d≤2k+1. In particular w<7, so the reduction of the chart-4 polynomial cleared at w vanishes at both digits. Its degree is at most floor(w/k)≤3. The two roots have equal multiplicity because Frobenius cubed exchanges them, so both are simple.

The chart-4 and outer divided differences are therefore units in this double disc. At each digit the two reduced normalized reads compare by an affine bijection from the same three outer values to the chart-4 set, just as on the quadruple’s simple digits. Trivial affine stabilizer of the sum-one chart-4 set makes it the very same bijection. Each outer label and each quadratic chart-2 label is thereby given the same exact chart-4 value in the double and quadruple discs. This repeats a full marked tuple across distinct parameters, impossible.

This closes **all of (2,3,4) at cap seven**.

```js
const mod=x=>(x%3+3)%3, enc=v=>v[0]+3*v[1]+9*v[2], dec=x=>[x%3,(x/3|0)%3,x/9|0];
const add=(a,b)=>enc(dec(a).map((v,i)=>mod(v+dec(b)[i]))), neg=a=>enc(dec(a).map(v=>mod(-v)));
function mul(a,b){const x=dec(a),y=dec(b),v=[0,0,0,0,0];for(let i=0;i<3;i++)for(let j=0;j<3;j++)v[i+j]+=x[i]*y[j];for(let k=4;k>=3;k--){v[k-1]+=v[k];v[k-3]+=2*v[k]}return enc(v.slice(0,3).map(mod));}
const sum=v=>v.reduce(add,0), products=(a,b,c)=>sum([mul(a,b),mul(a,c),mul(b,c)]);
const pow=(a,k)=>{let r=1;while(k--)r=mul(r,a);return r;};
const evalP=(p,x)=>p.reduceRight((y,k)=>add(mul(y,x),k),0);

const N=729, pack=(a,b)=>a+27*b;
const A=(x,y)=>pack(add(x%27,y%27),add(x/27|0,y/27|0));
const M=(x,y)=>{const a=x%27,b=x/27|0,c=y%27,d=y/27|0;return pack(add(mul(a,c),mul(2,mul(b,d))),add(mul(a,d),mul(b,c)));};
const minus=x=>pack(neg(x%27),neg(x/27|0));
const ev=(f,x)=>f.reduceRight((a,b)=>A(M(a,x),b),0);
const P=(x,c)=>A(A(M(M(x,x),x),minus(M(x,x))),c);

const powers=Array.from({length:N},(_,z)=>{let p=1,out=[];for(let j=0;j<=7;j++){out.push([0,p,A(p,p)]);p=M(p,z);}return out;});
const addTable=Array.from({length:N},(_,i)=>Uint16Array.from({length:N},(_,j)=>A(i,j)));
const P2=Uint8Array.from({length:N},(_,i)=>P(i,2)===0),P4=Uint8Array.from({length:N},(_,i)=>P(i,1)===0);
const polys=Array.from({length:3**8},(_,v)=>Array.from({length:8},(_,j)=>Math.floor(v/3**j)%3));
function bank(mask,pred,minDeg){const out=[];for(const f of polys){if(f.slice(minDeg).every(x=>!x))continue;
const s=new Uint16Array(N), h=new Map();
for(let z=0;z<N;z++){let a=0;for(let j=0;j<8;j++)if(f[j])a=addTable[a][powers[z][j][f[j]]];
if(mask[a]){s[z]=a+1;h.set(a,(h.get(a)||0)+1);} }
if(pred(h))out.push({f,s});}
return out;}

const X=bank(P2,h=>(h.get(2)||0)>=6&&[...h].filter(([a,k])=>a!==2&&k>=3).length===2,6);
const Y=bank(P4,h=>[...h.values()].filter(k=>k>=4).length===3,4);
const fro=x=>M(M(x,x),x), fc=x=>fro(fro(fro(x)));
const U=polys.filter(f=>f[4]&&!f[5]&&!f[6]&&!f[7]).map(f=>Uint16Array.from({length:N},(_,z)=>ev(f,z)));
let pair=0,count=0,max=0;const list=[];
for(const x of X)for(const y of Y){
 const k=[...Array(N).keys()].filter(z=>x.s[z]&&y.s[z]); if(k.length<12)continue;pair++;max=Math.max(max,k.length);
 const rat=k.filter(z=>z<27&&x.s[z]===3);
 const quad=k.filter(z=>z>=27&&x.s[z]!==3&&x.s[fc(z)]!==3&&y.s[z]===y.s[fc(z)]);
 if(rat.length<6||quad.length<6)continue;
 for(const u of U){
  for(const t of [...new Set(rat.map(z=>u[z]))]){
   if(t<3||t>=27||t!==Math.min(t,fro(t),fro(fro(t))))continue;
   const r=rat.filter(z=>u[z]===t),q=quad.filter(z=>u[z]===t);
   if(new Set(r.map(z=>y.s[z])).size<2||q.length<2)continue;
   count++;if(list.length<10)list.push([x.f,y.f,t,r,q]);
  }
 }
}
if(X.length!==420||Y.length!==900||U.length!==162||pair!==90||max!==18||count!==0)throw Error('quartic depth-seven census');
console.log({X:X.length,Y:Y.length,U:U.length,pair,max,count,list});
```
