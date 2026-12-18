# Exact unrestricted three-tone clock horizon

The shortest positive correlated phase horizon for {0,δ,2δ} is **T* = 7.9888301587268…**, specified exactly by the unique zero of the five equations below in a rational box of radius 10⁻¹⁴. A 10-state clock attains it. A dual certificate excludes all shorter continuous clocks, with no assumption on the number of states, and forces every optimum to have support contained in the same ten phase addresses (with slack sent to the third port). This settles this finite harmonic problem, not the location of Artin divisors.

This completes the lower side of [Littlewood’s independently certified ten-state construction](https://github.com/eliottcassidy2000/math/blob/ebb9b991cd2f1514c70d034f445234e5c304650c/research/littlewood-artin-three-tone-ten-state-contraction-clock.md) and the [previous unrestricted bracket](https://github.com/eliottcassidy2000/math/blob/35bc15300d1c44a2100b54ecd13dd234bc3730cb/research/cauchy-three-tone-clock-twenty-microradian-bracket.md).

## Exact primal and dual equations

For x,y,z≥0 summing to T, put M(x,y;T) equal to the five real readings: the uniform port means of cos θ, sin θ, cos 2θ, sin 2θ, and the uniform unordered pair mean of cos(θ−θ′). The named complex family is invariant, up to deterministic phases, under all three-port permutations after assigning slack to z. For a symmetric law the five readings exhaust all 18 tests; for an arbitrary exact law their expectations are zero.

The root (a,b,u,v,T) solves F=0 where

    F = u M(0,a;T) + v M(b,b;T) + (1−u−v) M(T/3,T/3;T).

The weights are positive and the permutations give respectively six, three and one states. The rational center and approximate inverse A are in the replay. With radius e=10⁻¹⁴, forward increment h=10⁻¹³, and forward matrix B, it checks ||I−AB||∞<10⁻⁵, ||A||∞<15, ||AF(center)||∞<e/2. Every second partial of F on this box and the increment segments is at most 100 in modulus: the largest phase slope is four and the only weight derivatives subtract two orbit terms. Thus the discrepancy ||DF(X)−B||∞ is at most 5·100(h/2+5e). The fixed-point map X−AF(X) is a contraction with constant below 1/2; A is invertible, so its fixed point is a true zero.

At the exact root choose d by the five linear equations: the dot products with M(0,a), M(b,b), ∂y M(0,a), (∂x+∂y)M(b,b) are zero, and d₅=1. The dual function G=−d·M also vanishes at the center, by the positive-weight primal identity. At the center its gradient vanishes by symmetry. At (b,b) its gradient vanishes by x↔y symmetry and the prescribed tangent equation; at (0,a) its edge derivative vanishes.

## Global nonnegativity certificate

The replay uses the approximate inverse H for the five dual rows, with norm below 7 and center defect below 10⁻¹¹. Every partial of every row as a function of a,b,T has magnitude below 100, including the rows that already take one derivative (differentiate the displayed sine and cosine formulas, where all phase slopes are at most four). The row-matrix norm changes by at most 1500e, so the inverse bound via the Neumann series gives ||d−H e₅||∞<5·10⁻¹¹. At nominal or rescaled triangle vertices the error in G, including the perturbation of T and arithmetic, is below 10⁻⁹.

By symmetry only the ordered chamber with nominal vertices (0,0), (0,T/2), (T/3,T/3) needs checking. Its subdivision repeatedly bisects all three sides. If the vertex coordinate ranges are X,Y, every marginal phase range is at most X+Y and every pair-difference range at most 2(X+Y). Subtract the first-order Taylor term at the barycenter. Variance is bounded by one fourth of range squared, so the interpolation error is less than 5(X+Y)², also allowing the negligible rational rounding and scale change. A cell passes if its three nominal vertex values exceed that bound plus 10⁻⁹.

The other way to pass is containment, as checked at its three vertices, in one of the three local boxes. Near (b,b) or the center, the true Hessian is positive definite on the box of radius 0.005: at its center each diagonal minus the off-diagonal absolute value exceeds 0.36 (the replay checks 0.37 before perturbation); each entry changes by less than 19 times the radius. For this last bound, in x,y coordinates the marginal coefficient for third derivatives is |d₁|+|d₂|+8(|d₃|+|d₄|)<12.4, the sum of phase changes for nonzero marginal Hessian terms is at most three times the radius, and the weighted pair-phase changes total at most seventeen times the radius, all divided by three. Thus there is strict convexity and just one zero in each interior box. Near (0,a), ∂xG>1 on the box of radius 0.001 intersected with x≥0: its center value exceeds 2, and the Hessian entries have absolute bound 20 directly from the phase slopes. On the edge x=0 the tangent second derivative exceeds 0.028 at the center and changes by less than 12 times the radius (sum the third powers of the edge phase slopes). The exact value and tangent derivative vanish there. These prove nonnegativity and isolate the edge zero. Nominal containment checks use radii 0.0049 and 0.00099 to leave slack for parameter and arithmetic changes. All 15,109 visited cells pass one of the two tests, maximum depth 18. Thus the only zeros worldwide are permutations of the three marked allocations.

A shorter clock would yield an exact law on this simplex by parking the unused time in z, always leaving z at least the positive horizon difference. For every sufficiently small fixed s≥0, translate its allocations by (s,0,−s). Each harmonic acquires only a constant phase, so the translated law is still exact and must also be supported on the finite zero set. Finitely many addresses cannot contain every such translate of even one support point. Hence no shorter horizon is possible.

## Exact arithmetic replay

All trig recurrences use integer scale 10^40, arguments of absolute value below 16, and Taylor degrees 160 or 159. The termwise roundoff in units of 1/Q accumulates with factorially bounded propagation at most cosh(16) per update; the first omitted term bounds the alternating tail. The resulting trig error is below 10⁻³⁰ and below 10⁻¹⁵ even after division by h in the forward differences. Geometry subdivision rounding is at most 30/Q per coordinate; the displayed margins and strict coefficient slack cover it. No approximate LP solver or floating-point trig is used by the certificate.

```js
const Q=10n**40n;
const abs=x=>x<0n?-x:x;
function sc(x,odd){
 if(abs(x)>16n*Q)throw Error("angle");
 let j=odd?1:0,t=odd?x:Q,v=t;
 for(;j+2<=160;j+=2){t=-(t*x*x)/(Q*Q*BigInt((j+1)*(j+2)));v+=t;}
 return v;
}
const R=(n,k=12)=>BigInt(n)*Q/10n**BigInt(k), mul=(a,b)=>a*b/Q;
const norm=x=>x.reduce((s,y)=>s+abs(y),0n);
const dot=(x,y)=>x.reduce((s,v,i)=>s+mul(v,y[i]),0n);
const mat=(A,B)=>A.map(row=>B[0].map((_,j)=>dot(row,B.map(r=>r[j]))));
const defect=(A,B)=>mat(A,B).reduce((s,row,i)=>{const v=norm(row.map((x,j)=>x-(i===j?Q:0n)));return v>s?v:s},0n);
const P=[3380846624052047,1300763749756514,496293063050804,360849794092053,7988830158726786].map(x=>R(x,15));
const A=[[7428174,-254784075,-166644114,12313676,229952309],[-23939632,-168254925,-121696653,-79068700,61660573],[-77739,-68013124,40203735,1727872,-40106536],[43552899,45454071,-47253501,8284037,15616740],[149998732,-430371113,-196355218,-184692145,293398388]].map(r=>r.map(x=>R(x,8)));
const H=[[214957703111469,177010577587576,-54658744277953,-20013938018970,51124593011368],[-330012426479732,-79360760720424,40954711253736,-28077065514491,-146684893537167],[-68067103874832,-96008865127742,-6327650524676,-29023387828143,-66924436506575],[-42293503846402,4463831907327,77951250925427,-14525582440602,-62949270463533],[0,0,0,0,100000000000000]].map(r=>r.map(x=>R(x,14)));
function der(x,y,T,dx,dy,k){
 const Z=[x,y,T-x-y], D=[dx,dy,-dx-dy];
 // Explicit terms, component order cos,sin,cos2,sin2,pair cos.
 const trig=(t,m,o)=>k===0?sc(m*t,o):k===1?(o?1n:-1n)*sc(m*t,!o): -sc(m*t,o);
 const fac=(v,m)=>k===0?1n:k===1?m*BigInt(v):(m*BigInt(v))**2n;
 let z=[0n,0n,0n,0n,0n];
 for(let i=0;i<3;i++){
  for(let j=0;j<4;j++){const m=j<2?1n:2n;z[j]+=fac(D[i],m)*trig(Z[i],m,j%2===1);}
  const q=(i+1)%3;z[4]+=fac(D[i]-D[q],1n)*trig(Z[i]-Z[q],1n,false);
 }
 return z.map(v=>v/3n);
}
const val=(x,y,T)=>der(x,y,T,0,0,0);
function F(p){const [a,b,u,v,T]=p,W=[u,v,Q-u-v],M=[val(0n,a,T),val(b,b,T),val(T/3n,T/3n,T)];return M[0].map((_,i)=>dot(W,M.map(w=>w[i])));}
const h=R(1,13), eps=R(1,14), f=F(P);
const B=P.map((_,j)=>F(P.map((x,i)=>x+(i===j?h:0n))).map((x,i)=>(x-f[i])*Q/h)).reduce((s,row)=>s.length?s.map((r,i)=>r.concat(row[i])):row.map(x=>[x]),[]);
if(defect(A,B)>=R(1,5)||A.some(r=>norm(r)>=15n*Q)||A.some(row=>abs(dot(row,f))>=eps/2n))throw Error("contraction");
const [a,b,u,v,T]=P, c=T/3n;
const M=[val(0n,a,T),val(b,b,T),der(0n,a,T,0,1,1),der(b,b,T,1,1,1),[0n,0n,0n,0n,Q]];
if(defect(H,M)>=R(1,11)||H.some(r=>norm(r)>=7n*Q))throw Error("dual");
const d=H.map(row=>row[4]), G=(x,y,dx,dy,k)=>-dot(d,der(x,y,T,dx,dy,k));
if(G(0n,a,1,0,1)<2n*Q||G(0n,a,0,1,2)<R(29,3))throw Error("edge derivatives");
for(const t of [b,c]){
 const xx=G(t,t,1,0,2), yy=G(t,t,0,1,2), xy=(G(t,t,1,1,2)-xx-yy)/2n;
 if(xx-abs(xy)<R(37,2)||yy-abs(xy)<R(37,2))throw Error("interior curvature");
}
const V=new Map();
function g(p){const key=p.join();if(!V.has(key))V.set(key,G(...p,0,0,0));return V.get(key);}
const mid=(p,q)=>p.map((v,i)=>(v+q[i])/2n);
const near=(p,x,y,r)=>abs(p[0]-x)<r&&abs(p[1]-y)<r;
const stack=[[[0n,0n],[0n,T/2n],[c,c],0]];let visited=0,depth=0,nearCount=0;
while(stack.length){
 const [p,q,r,j]=stack.pop(), S=[p,q,r];visited++;depth=Math.max(depth,j);
 if(S.every(P=>near(P,0n,a,R(99,5)))||[b,c].some(t=>S.every(P=>near(P,t,t,R(49,4))))){nearCount++;continue;}
 const span=f=>{const A=S.map(f).sort((a,b)=>a<b?-1:a>b?1:0);return A[2]-A[0];};
 const X=span(p=>p[0]),Y=span(p=>p[1]); const L=X+Y;
 // Actual Hessian directional interpolation: sum of marginal coefficients < 8,
 // pair coefficients < 1.01, and each phase and pair range <= 2(X+Y).
 // Overall Taylor/variance loss <= 5 (X+Y)^2.
 if(S.every(p=>g(p)>5n*mul(L,L)+R(1,9)))continue;
 if(j>=25)throw Error("unresolved "+JSON.stringify(S.map(p=>p.map(x=>Number(x)/1e40))));
 const pq=mid(p,q),qr=mid(q,r),pr=mid(p,r);
 stack.push([p,pq,pr,j+1],[q,pq,qr,j+1],[r,pr,qr,j+1],[pq,pr,qr,j+1]);
}

console.log({visited,depth,nearCount,gridNodes:V.size});
```

The key transfer from the earlier [interval Fejér certificates](https://github.com/eliottcassidy2000/math/commit/c559ff6340e5511d55dcd6fad7ec8fdd47261500) is a global sign cover, but at a zero the fixed positive-margin test has to be replaced by local curvature. [Marked matrix halves](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md) explain why to keep the pair-difference row beside the four marginal rows. The [classical tournament determinant archive](https://github.com/eliottcassidy2000/math/commit/f278136069cb2bae4cbd3dcc820c2359a84a9f48) supplies the same distinction between a small exact invariant and verification by a large census. In contrast to the seven-state rigidity result, the zero set here comes from a supporting function on the entire continuous simplex.
