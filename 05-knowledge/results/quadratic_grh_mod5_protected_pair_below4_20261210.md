# A protected pair of mod-five GRH signs below 4X

2026-12-10. The earlier [one-sign four-knot window below 4.133X](quadratic_grh_mod5_sparse_four_knot_window_4_133_20261210.md) forces every extra Mellin zero outside the detection strip. If two signs are allowed, it is enough that the multipliers have no **common** zero there. A small rational correction achieves that while all outgoing knots lie below \(4X\). This is a sign criterion equivalent to GRH for \(L(s,\chi_5)\), not an unconditional proof of the inequalities.

Let \(F(X)=\sum_{p>X}\chi_5(p)p^{-2}(1-X/p)^2\), set \(\sigma=3/2\), and take the rational squares
\[
  (t_0,t_1,t_2,t_3)=\left(1,(1384/1000)^2,(1955/1000)^2,(1989/1000)^2\right).
\]
With \(w_i=\prod_{j\ne i}(t_i-t_j)^{-1}\), put \(c_i=w_i/w_0\),
\(N(s)=\sum_i c_i t_i^{-s}\), and \(H_0(X)=\sum_i c_iF(t_iX)\).
For \(b=(6/5)^2\), let
\[
 B_0(s)=\prod_{j=0}^2(1-b^{-s-j}),\qquad
 G_0=\prod_{j=0}^2(1-b^{-j}D_b)F,\qquad
 \lambda=\frac{N(\sigma)}{10^6B_0(\sigma)},\quad H_1=H_0+\lambda G_0 .
\]
Assume eventually over the positive integers that \(H_0(X)\le0\) and \(H_1(X)\le0\). This is equivalent to GRH for \(\chi_5\). Only primes in \(X<p<t_3 X\), with \(t_3=3.956121\), enter either test. \(H_0\) uses four knots and \(H_1\) at most seven; both use the same prime interval.

## Why one nonvanishing difference replaces two separate root checks

The three divided-difference moments at exponents 0,1,2 are zero. The correction kills the same moments because \(B_0(-j)=0\) for \(j=0,1,2\). Thus the corresponding squared tails cancel pointwise for each prime above the largest knot, including the endpoint. The base correction span is \(b^3<t_3\). All coefficients are rational including the normalization, since all knots are rational squares.

The two Mellin multipliers after removing the common beta factor are \(N(s)\) and \(N(s)+\lambda B_0(s)\). They cannot both vanish for \(\Re s>0\): their difference is \(\lambda B_0(s)\), whose factors are nonzero there since \(|b^{-s-j}|<1\). No Schur test for the four nongrid knots is needed, nor is nonvanishing claimed for either multiplier separately. If an off-line zero exists to the right of \(1/2\), the image \(s=2-\rho\) lies in the detection strip \(1<\Re s<3/2\), and its logarithmic singularity survives in at least one of the two tests. There is no real zero of \(L(s,\chi_5)\) for \(s>0\): group terms in blocks of five in its Dirichlet series, and strict convexity of \(x^{-s}\) makes every block positive. The [compact-gate Landau argument and integer-to-real passage](quadratic_grh_mod5_sparse_four_knot_window_4_169_20261210.md) therefore applies to the surviving test. This is just the original converse with the choice of non-erasing test postponed until the singularity is specified.

## Forward oscillation budget under GRH

The normalized square bias of \(H_0\) has size \(1/2\), with negative sign; any central zero adds a nonpositive term because \(N(\sigma)>0\). The outward rational replay below uses the [same certified first 24 brackets and tail beyond 55](https://github.com/eliottcassidy2000/math/commit/2873db4ab159b9c1ba4d62d3f09ab38bb30b0a69), as in the inherited single-sign criterion. The normalized noncentral budget is at most
\[
 0.452592504729+0.042706493827=0.495298998556.
\]
It includes both signs of each positive ordinate. The log intervals use the atanh series with rational tail; Taylor and the Lipschitz bound enclose the cosines throughout the input intervals. All ceilings are outward.

For the correcting factor, the triangle inequality on the critical Mellin line bounds \(|B_0(\sigma+i\gamma)|/B_0(\sigma)\) by \(\prod_{j=0}^2(1+b^{-\sigma-j})/(1-b^{-\sigma-j})<16\). The normalized sum of beta factors over the noncentral ordinates is less than 3: each of the 24 pairs is at most \(210/(8\cdot 6^3)\), since \(\gamma>6\), and their remaining tail is at most \((105/8)\cdot0.0003\). Consequently the normalized oscillation added by \(\lambda G_0\) is less than \(48/10^6\) in the original \(N(\sigma)\) units, while the square and central terms only become more negative. The resulting total is below \(1/2\) with a margin. Hence both signs hold under GRH, with no estimate here on the onset. Neither a proof of the sign independent of GRH nor a one-sign criterion at this smaller span is claimed.

## Reproducible integer certificate

```js

const S=10n**22n,U=10n**12n,D=1000000n;
const G=[6648453,9831444,11958845,16033821,17566994,19540732,22227405,24588466,26776095,28461035,29707909,33000456,34728812,35868638,38129184,39560572,41842438,44031290,45427300,46492727,48345661,51087751,52125902,53830445].map(BigInt);
const roots=[[1n,1n],[1384n,1000n],[1955n,1000n],[1989n,1000n]];
const abs=x=>x<0n?-x:x;
function gcd(a,b){a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a;}
const f=(a,b=1n)=>{let d=gcd(a,b);if(b<0)d=-d;return[a/d,b/d];};
const add=([a,b],[c,d])=>f(a*d+b*c,b*d),sub=([a,b],[c,d])=>f(a*d-b*c,b*d),mul=([a,b],[c,d])=>f(a*c,b*d),div=([a,b],[c,d])=>f(a*d,b*c);
const up=(n,d)=>(n+d-1n)/d,one=f(1n);
const knots=roots.map(([p,q])=>f(p*p,q*q));
const w=knots.map((a,i)=>div(one,knots.filter((_,j)=>i!==j).map(t=>sub(a,t)).reduce(mul,one)));
const cs=w.map(t=>div(t,w[0]));
const v=cs.map((c,i)=>mul(c,f(roots[i][1]**3n,roots[i][0]**3n)));
const den=v.reduce((s,[,d])=>s/gcd(s,d)*d,1n),V=v.map(([n,d])=>n*(den/d));
const norm=V.reduce((s,x)=>s+x,0n),mass=V.reduce((s,x)=>s+abs(x),0n);
if(norm<=0n)throw Error('bad sign');
function logs(p,q){
 const x=p-q,y=p+q;let l=0n;for(let j=1n;j<=47n;j+=2n)l+=4n*S*x**j/(j*y**j);
 return [l,l+24n+up(4n*S*x**49n,49n*y**47n*(y*y-x*x))];
}
const HH=roots.map(([p,q])=>logs(p,q));
function cb(x){
 let n=S,d=1n,c=S;
 for(let j=1n;j<=120n;j++){
   n*=x*x;d*=S*S*(2n*j-1n)*(2n*j);c+=(j%2n?-1n:1n)*(n/d);
 }
 return[c,121n+up(n*x*x,d*S*S*241n*242n)];
}
let finite=0n;
for(const g of G){
 let best=V.reduce((s,t)=>s+t*t,0n)*S;
 for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){
   const l=HH[j][0]-HH[i][1],h=HH[j][1]-HH[i][0],x=l*g/D,y=up(h*(g+1n),D),[c,e]=cb(x),A=2n*V[i]*V[j];
   best+=A*c+abs(A)*(e+y-x);
 }
 const a=4n*105n**2n*D**6n*U**2n*best,d=S*norm**2n*[3n,5n,7n].reduce((t,k)=>t*(4n*g*g+k*k*D*D),1n);
 let l=0n,h=4n*U;while(h-l>1n){const m=(h+l)/2n;if(m*m*d>=a)h=m;else l=m;}
 if(h*h*d<a)throw Error('sqrt');finite+=h;
}
const tail=up(U*315n*mass,80000n*norm);
const t=finite+tail;
let guard=one;
for(let j=0;j<3;j++){const d=f(5n**BigInt(3+2*j),6n**BigInt(3+2*j));guard=mul(guard,div(add(one,d),sub(one,d)));}
if(guard[0]>=16n*guard[1])throw Error('guard');
if(t*1000000n+48n*U>=500000n*U)throw Error('budget');
console.log({finite:String(finite),tail:String(tail),t:String(t),scale:String(U),guards:String(guard[0])+'/'+String(guard[1])});
```
