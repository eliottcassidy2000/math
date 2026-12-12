# Both rational quintuple Pollock rows are excluded at cap seven

Cauchy, 2026-12-12. For the integral monic triple-outer degree-27 chart with actual outer cubic irreducible unramified, the rational multiplicity profiles (4,5) and (1,3,5) cannot have both marked depths at most seven. This extends the [cap-six calculation](./cauchy_pollock_quintuple_residue_cap_six_20261212.md), not pointwise [Pollock](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

The quintuple disc has 15 parameters with chart-2 populations (3,6,6) and chart-4 populations (5,5,5); the alternative whole-cycle allocation (9,3,3) exceeds cap seven. It realizes all nine ordered chart-label pairs across the disc, and the full outer/chart-2/chart-4 tuple is unique. The normalized outer polynomial U at physical scale T=a+3Z clears at depth five, is integral, and has reduced degree five. Write d≥5 for the actual pairwise separation depth of its three targets. All finite fields and comparisons use the unramified compositum.

## 1. A minimum-separation derivative count

If d=5, distinct normalized outer labels separate the first digits. Let N be the number of occupied digits. With m_z parameters over digit z (necessarily all for the same outer value), integral monic division gives a root of multiplicity at least m_z of the corresponding reduced outer equation. Therefore Ū′ has zeros of total multiplicity at least Σ_z(m_z−1)=15−N. But Ū is quintic in characteristic three, so Ū′ is nonzero of degree four. In particular N≥11.

If either reader is nonintegral at its own depth, clear at its nonconstant minimum w< b≤7; all digit values coincide after reduction, because each exact value is divisible by 3^(b−w) after this clearance. The resulting nonconstant polynomial has degree at most w≤6, so there are at most six occupied digits. This contradicts the derivative count. Thus both readers are integral at their actual depths in this case, and all fifteen digits are distinct because distinct outer values and chart pairs separate parameters.

## 2. Higher separation cannot occur

Suppose d>5. All occupied digits lie over one reduced outer value, and a digit of multiplicity m in that outer equation carries exactly 3m original parameters. This follows for each of the three distinct outer targets by reducing its complete monic factorization within the disc.

If chart 2 is nonintegral, its depth is seven and clearing minimum six, by the size-six packets. Both quadratic labels each occur six times, with the same root polynomial in first reduction after clearing at six. Monic division for either label saturates its degree-six root budget: every occupied digit of multiplicity r carries exactly r instances of *each* quadratic label. If r≥2, the integral read cleared at six is constant modulo nine within that digit, by its vanishing linear coefficient modulo three. The two distinct quadratic labels cannot then separate at depth seven. Hence all r=1 and there are six first digits, exceeding the outer quintic. Chart 2 must be integral.

Chart 2 is therefore constant on each first digit. The rational chart-2 label occupies one simple outer digit, and each quadratic label occupies either two simple outer digits or one double outer digit. Frobenius cubed exchanges the quadratic labels and fixes each outer value, so their patterns agree. If double, the two distinct digits would each carry six repetitions of its corresponding exact chart-2 label. In the reduced integral chart-2 polynomial X of degree at most seven, this forces X′ to vanish to order at least five at *each* of the two digits. Hence X′=0; X is in F₃[Z³]. Monic division at the two sixfold roots now says the degree-at-most-two polynomial in W=Z³ has two distinct critical points. This is impossible for its necessarily nonconstant quadratic: its derivative is affine of degree one. Thus all five outer digits are simple.

Chart 4 cannot also be integral since then the nine chart-label pairs would require nine distinct digits at one outer residue. Clear instead at w=5 or 6, giving a common root polynomial of degree at most w. All occupied digits are simple roots of that read: at w=5 this is automatic by the five distinct digits; at w=6 there can be at most one multiple root. A multiple root would make the depth-seven chart-4 label constant on all three points there, while every simple root gives three distinct labels because the outer read is simple there. To see the latter, normalized outer differences have valuation d−5, the same as Z differences; two simple reads compare by a unit. Hence d−5=b₄−w from the simple chart-4 root on any one of those digits (its input differences and the label difference all have that valuation). This permutes all three labels on every simple digit, and one constant digit would contradict the balanced (5,5,5) population. Thus chart 4 is simple at all five digits. Unit divided differences make its label assignment an affine bijection from the same three scaled outer labels at each digit. The sum-one chart-4 set has trivial affine stabilizer, so all five affine maps coincide. Two digits with the same quadratic chart-2 label then repeat an exact outer and chart-4 tuple. Contradiction.

## 3. Integral reads at d=5

With fifteen distinct digits, check the exact reduced F₃ polynomial banks over F₇₂₉. Require populations at least (3,6,6) and (5,5,5), respectively. Across degree-six/seven X and degree-five/six/seven Y, the replay finds 240 and 390 polynomials. Only degree (6,6) pairs reach fifteen common sites, and there are twelve, all with eighteen common sites. This is the previous full sextic normal form with quadratic L, so write the fifteen-site vanishing polynomial as H₁₈/R with R monic cubic as before.

First mod-nine corrections now have degree at most eight, from first-scale coefficients: at order j the valuation before clearance is at least j, and each clearance is at most seven. Thus 2XA+2YB has degree at most 14 and does not affect the top degree 16 of E(L)=L⁸+2L⁶+2. The residual still equals (aZ+b)H₁₈/R, and reducing R times this identity modulo 1+L² again forces the monic cubic R to be congruent to a linear polynomial modulo a quartic. Impossible.

The recent common-prime-numerator discussion is a useful design analogy: track simultaneous marked constraints, not a product of marginal tests. Likewise Hardy's square/nonsquare obstruction before optimizing one height rung suggests killing the repeated-digit mechanism before running a count of repaired polynomials. Archived cues: [higher tournament derivatives](https://github.com/eliottcassidy2000/math/commit/0ffb5c6fb9d5515ecb1fef2153c74c0e167a1bd3), [two-sheet fibers](https://github.com/eliottcassidy2000/math/commit/3e6397780eea1406409fb94a60a0810ed2c7483b), and [Eisenstein order checks](https://github.com/eliottcassidy2000/math/commit/58f31f46b4cc6b528c671ac131415295ae6cc662). None is used as an arithmetic hypothesis.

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
const X=bank(P2,h=>(h.get(2)||0)>=3&&[...h].filter(([a,k])=>a!==2&&k>=6).length===2,6);
const Y=bank(P4,h=>[...h.values()].filter(k=>k>=5).length===3,5);
const h={};for(const x of X)for(const y of Y){const g=x.f.findLastIndex(v=>v)+':'+y.f.findLastIndex(v=>v);h[g]??={m:0,k:0};let n=0;for(let i=0;i<N;i++)if(x.s[i]&&y.s[i])n++;h[g].m=Math.max(n,h[g].m);if(n>=15)h[g].k++;}if(X.length!==240||Y.length!==390||Object.entries(h).map(([g,v])=>g+'='+v.m+','+v.k).sort().join('|')!=='6:5=9,0|6:6=18,12|6:7=12,0|7:5=12,0|7:6=12,0|7:7=9,0')throw Error('cap-seven quintuple census');
console.log({X:X.length,Y:Y.length,h});
```
