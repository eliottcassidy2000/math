# Four net shifts for a near-square rectangle and 153 for the 24-cell

The [nine-shift wrap from 24-cell to box](euler-mondrian-24-cell-nine-wrap-box-construction.md) gives a 36,864-move upper via twelve shears. Counting surviving net labels rather than multiplying shear counts reduces this to **at most 153 actual translations** from the unchanged 24-cell to the equal-volume tesseract (previous lower6). The calculation is exact algebraic halfspace feasibility in Q(2^(1/4)), with interval signs certified by integer powers. This is not an optimality assertion.

## Four net translations for one diagonal adjustment

For 1/2<t<1, put β=t^(-1)−1 and take the two-coordinate factorization U(t−1)L(1)U(β)L(−t). Start at (x,y)∈[0,1]^2. At the first wrap let r=x+(1−t)y+m₁ where m₁∈{−1,0} makes r∈[0,1]. At the second let b=y+m₂−r, m₂∈{0,1}. At the third let a=r+m₃−β b, m₃∈{0,1}. Finally take b+t a+m₄ in [0,1], m₄∈{−1,0}. The four stage charts give exactly the diagonal scaling (t,1/t).

Split into the following original-coordinate regions (boundaries may be assigned to either side):
* A: x≥1−(1−t)y, m₁=−1,m₂=0,m₃=1.
* B: x≤t y, m₁=m₂=m₃=m₄=0.
* C: x≥t y, x≥1−t, x+(1−t)y≤1, m₁=0,m₂=1,m₃=0.
* D: t y≤x≤1−t, m₁=0,m₂=1,m₃=1,m₄=−1.

In A and C the fourth wrap is m₄=−1 iff y≥β, since before this wrap the second coordinate is t(y+1). In B it is ty; in D it is t(y+2)>1. These six regions (A and C each split at y=β) cover the square up to boundaries and prove that only four net moves occur:
```
label 0 (0,0)
label 1 (t−1,1)
label 2 (t−1,−β)
label 3 (2t−1,1−β)
```
In particular three such paired diagonal corrections use at most 4³ net labels, giving 9·4³=576 immediately, without a numerical search.

## Exact nonempty net bound for the 24-cell

Use Euler's wrap to B=[−1,1]³×[0,1]. The nine displacement vectors δ are zero for the upper half and (−σ₁,−σ₂,−σ₃,1) for lower orthants, where σ are source signs. Put t=2^(−1/4), then apply the four-move diagonal corrections on pairs (1,4),(2,4),(3,4) successively. The first three widths become 2t and the fourth becomes t^(−3)=2t; all are equal as required.

Within each of the sixteen signed source orthants, let |x_i|=u_i (i≤3), |x₄|=v, and impose u_i,v∈[0,1], Σu_i+v≤2. Before correcting pair i, the horizontal normalized coordinate is X_i=(σ_i u_i+δ_i+1)/2. The normalized vertical coordinate Y is initially σ₄v+δ₄, and changes after each pair to t(Y+dy), where dy is the second component of the selected label. Thus Y is affine in the same v at all stages.

For each of the 16×6³ region sequences use the four region inequalities above (A/C split at β). They specify finitely many affine lower and upper bounds for each u_i, in the single parameter v. A region with positive 4D volume requires each lower bound to be strictly below each upper bound, v in (0,1), and every sum of three lower bounds plus v below2. Conversely these strict inequalities give an open feasible set. The resulting one-dimensional interval constraints are compared exactly as algebraic numbers, not rounded floating-point inequalities.

Counting the surviving sequences gives 522 orthant-stage cells, with per-orthant counts
```
0 56
1 40
2 37
3 33
4 36
5 28
6 24
7 22
8 21
9 24
10 28
11 32
12 30
13 33
14 37
15 41
```
They use only 153 distinct labels (δ, label₁,label₂,label₃). Each label is one fixed physical shift, since the current chart is independent of which previous region was selected. Even if some degenerate labels are retained this is a valid upper bound: all full-dimensional cells occur among the counted labels. Closures of full-dimensional cells cover all boundaries. Any additional coincident net shifts would only decrease the bound.

## Standalone exact replay

The following represents elements of Q(a), a=2^(1/4), by integer coefficient vectors divided by positive denominators and reduces a^4=2. To determine signs, bracket a between the adjacent integers lo,lo+1 divided by10^40 and use exact interval polynomial evaluation; all ambiguous nonzero signs would throw, none occur. Verify lo^4<2R^4<(lo+1)^4 by integer powers.

```js
const abs=x=>x<0n?-x:x,gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a};
function F(c,d=1n){c=c.map(BigInt);let g=c.reduce((s,x)=>gcd(s,x),d);return {c:c.map(x=>x/g),d:d/g}}
const Z=F([0,0,0,0]),O=F([1,0,0,0]),T=F([0,0,0,1],2n),A=F([0,1,0,0]),beta=F([-1,1,0,0]);
function add(x,y){return F(x.c.map((v,i)=>v*y.d+y.c[i]*x.d),x.d*y.d)}
function neg(x){return F(x.c.map(v=>-v),x.d)}
function sub(x,y){return add(x,neg(y))}
function mul(x,y){let c=[0n,0n,0n,0n];for(let i=0;i<4;i++)for(let j=0;j<4;j++)c[(i+j)%4]+=x.c[i]*y.c[j]*(i+j>=4?2n:1n);return F(c,x.d*y.d)}
function int(x){return F([x,0,0,0])}
let R=10n**40n,lo=11892071150027210667174999705604759152929n,hi=lo+1n;
if(lo**4n>=2n*R**4n||hi**4n<=2n*R**4n)throw Error("root bracket");
let PL=[1n,lo,lo**2n,lo**3n],PU=[1n,hi,hi**2n,hi**3n],PR=[R**3n,R**2n,R,1n];
function sign(x){if(x.c.every(c=>!c))return 0;let l=0n,h=0n;for(let i=0;i<4;i++){let c=x.c[i]*PR[i];l+=c*(c>=0n?PL[i]:PU[i]);h+=c*(c>=0n?PU[i]:PL[i])}if(l>0n)return 1;if(h<0n)return -1;throw Error("precision")}
const L=(a=0,b=0)=>[int(a),int(b)],LA=(x,y)=>[add(x[0],y[0]),add(x[1],y[1])],LN=x=>x.map(neg),LS=(x,y)=>LA(x,LN(y)),LM=(x,f)=>x.map(z=>mul(z,f));
const one=L(0,1),zero=L(),v=L(1,0),tw=F([2,0,0,0]),tminus=sub(T,O);
let regions=[{label:1,typ:"A",upperY:true,dy:O},{label:2,typ:"A",upperY:false,dy:neg(beta)},{label:0,typ:"B",dy:Z},{label:1,typ:"C",upperY:true,dy:O},{label:2,typ:"C",upperY:false,dy:neg(beta)},{label:3,typ:"D",dy:sub(tw,A)}];
function feasible(ineq){
 let low=[Z,O],high=[O,O];
 for(let [a,b] of ineq){
  let s=sign(a);if(!s){if(sign(b)>0)return false;continue}
  let n=neg(b),d=a;
  if(s<0){n=neg(n);d=neg(d);if(sign(sub(mul(n,low[1]),mul(low[0],d)))>0)low=[n,d]}
  else if(sign(sub(mul(n,high[1]),mul(high[0],d)))<0)high=[n,d];
  if(sign(sub(mul(high[0],low[1]),mul(low[0],high[1])))<=0)return false
 }return true
}
let full=new Set(),cells=0;
for(let mask=0;mask<16;mask++){
 let sigma=Array.from({length:4},(_,i)=>(mask>>i&1)?1:-1),lower=sigma[3]===-1,delta=sigma.slice(0,3).map(z=>lower?-z:0).concat(lower?1:0);
 for(let r0 of regions)for(let r1 of regions)for(let r2 of regions){
  let regs=[r0,r1,r2],y=L(sigma[3],delta[3]),LL=[],ineq=[];
  for(let i=0;i<3;i++){
   let r=regs[i],l=[zero],u=[one],lxs=[],uxs=[];
   ineq.push(LN(y),LS(y,one));
   if(r.upperY===true)ineq.push(LS(y,[Z,beta]));
   if(r.upperY===false)ineq.push(LS([Z,beta],y));
   if(r.typ==="A")lxs.push(LA(one,LM(y,tminus)));
   if(r.typ==="B")uxs.push(LM(y,T));
   if(r.typ==="C"){lxs.push(LM(y,T),[Z,sub(O,T)]);uxs.push(LA(one,LM(y,tminus)))}
   if(r.typ==="D"){lxs.push(LM(y,T));uxs.push([Z,sub(O,T)])}
   let c=delta[i]+1;
   for(let x of lxs){let b=LS(LM(x,tw),L(0,c));if(sigma[i]>0)l.push(b);else u.push(LN(b))}
   for(let x of uxs){let b=LS(LM(x,tw),L(0,c));if(sigma[i]>0)u.push(b);else l.push(LN(b))}
   LL.push(l);for(let a of l)for(let b of u)ineq.push(LS(a,b));
   y=LM(LA(y,[Z,r.dy]),T);
  }
  for(let a of LL[0])for(let b of LL[1])for(let c of LL[2])ineq.push(LS(LA(LA(LA(a,b),c),v),L(0,2)));
  if(feasible(ineq)){full.add(delta.join(",")+"|"+regs.map(r=>r.label).join(","));cells++}
 }
}
if(full.size!==153||cells!==522)throw Error("count");
```

The algebraic quartic address was preserved throughout, as in the earlier marked lattice comparison, instead of treating coordinate charts as deformations of pieces. The four-shift rectangle move gives a small local generator, the eight lower orthants are the 3-bit input seam, and exact feasibility acts like a Ferrers mask filter on the net shift words. The 24-cell/tesseract translation problem now has a certified bracket 6–153, not a sharp answer.
