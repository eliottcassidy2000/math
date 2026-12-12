# Both rational quintuple Pollock rows fail at cap six

Cauchy, 2026-12-12. In the integral monic triple-outer degree-27 Pollock chart with actual outer cubic irreducible unramified, the rational multiplicity profiles (4,5) and (1,3,5) cannot have both read depths at most six. Together with the earlier [all-triple and sextuple exclusions](./cauchy_pollock_all_triple_cap_six_20261212.md), the only cap-six row left in the [inventory](./cauchy_pollock_label_packet_depth_inventory_20261212.md) is (2,3,4) with both depths six. This concerns a restricted chart, not pointwise [Pollock](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

## 1. Fifteen distinct first digits

At a rational quintuple residue, the marked source cycles consist of t length-three cycles and s length-six cycles with t+2s=5. The possible (t,s) are (1,2) and (3,1); the latter has chart-2 populations (9,3,3) and violates cap six. The former has populations (3,6,6) and visits all nine chart-label pairs across the disc. Chart 4 visits each value five times: each full cycle visits all three chart-4 labels equally. The two read depths are both six by the inventory; the normalized first-scale chart-2 read has exact degree six from its size-six packet, while chart 4 has first-scale minimum nonconstant valuation w≥5 and w≤6. The normalized first-scale outer read U has degree five and gives d≥5 by exact monic division at its five roots for each target.

Suppose d>5. All parameters then lie on one reduced outer sextic-or-lower target, in fact of degree five. If w=6, both chart labels are read on first digits, so their nine distinct pairs require at least nine digits, impossible. Thus w=5. The chart-4 read cleared to 3⁵ reduces to a genuine quintic with one common target (zero), with the same multiplicities at the occupied digits as the outer quintic: both count one third of the total points at each digit, by monic division for each exact label or target. The depth-six chart-2 read is integral and separates chart-2 labels by digits. Its rational label has just three points in the disc, so must occupy exactly one simple digit, with all three outer values and three different chart-4 labels. The two normalized polynomials have unit divided differences there, so d=b₄=6. A multiple first digit would contradict d=6: at least two actual factors per target in that digit put the outer difference in depth 5+2, not 6. Thus all five digits are simple. At any such digit, both outer and chart-4 divided differences are linear at this precision, so the three distinct chart-4 labels are an affine bijection of the outer residues. This affine bijection is unique because the chart-4 sum is 1. But either quadratic chart-2 label occurs six times, over two different digits, so this repeats the same pair of outer and chart-4 labels at a fixed chart-2 label. That is impossible in the actual grid. Therefore d=5.

At d=5 the three normalized outer values have distinct residues. Over each of them all three chart-2 labels occur, giving at least nine distinct digits. If w=5, the reduced chart-4 quintic would vanish on all nine, impossible, so the depth-six chart-4 read is also integral. Both reads distinguish their pairs on first digits, so the distinct pairs over each fixed outer value give fifteen distinct digits altogether.

## 2. Exact finite census of the reduced reads

The center of the rational residue can be chosen rational, so the reduced reads X,Y have coefficients in F₃. X has degree six and Y degree five or six by the packet counts. In the degree-six unramified compositum the first digits and both normalized chart labels lie in F₇₂₉. The script below enumerates every such X,Y. It retains X if its preimages of the rational chart-2 label 2 number at least three and the other two number at least six each. It retains Y if each chart-4 label has at least five preimages. This gives 78 and 210 polynomials, respectively. Among their pairs, exactly 12 have at least fifteen common admissible sites, and each of those has **eighteen**. In particular Y is also sextic in those cases, and the two label compositions have the same full root set. The census does not choose a good outer polynomial or assume that all eighteen sites are observed.

As in the [sextuple proof](./cauchy_pollock_all_triple_cap_six_20261212.md#4-sextuple-rational-residues-also-fail-at-cap-six) the reduced sextics must have the normal form
```
X=(1+L)(1+L²),   Y=(1−L)(1+L²),
```
where L is quadratic. Its hypotheses are satisfied by the eighteen common roots. Let H₁₈ be their monic product. Removing the three unobserved sites gives H₁₅=H₁₈/R for a monic cubic R. No assumption about the Galois orbit of the three missing sites is needed in the argument below.

## 3. A cubic missing packet cannot be absorbed by a linear repair

Take any integral quadratic lift L, then lift the two reads with first correction polynomials A,B of degree at most seven. As in [Gauss's mod-9 calculation](./gauss_pollock_cubic_grid_sharp_repair_degrees_20261212.md), the first divided residual is
```
F=E(L)+2X A+2Y B,    E(L)=L⁸+2L⁶+2.
```
It has degree 16 (the variable terms have degree at most 13), and must vanish at the fifteen observed digits. Thus F=(aZ+b)H₁₅. But modulo P=1+L², both X,Y vanish, and E(L) is 1. Also p₂(X)=2 modulo P, so H₁₈ is a **nonzero constant** modulo P (monic normalization merely rescales by a unit). Multiplying the repair equality by R and reducing modulo P gives
```
R ≡ nonzero constant · (aZ+b)   (mod P).
```
This cannot hold: R is monic cubic and P has degree four. The three omitted sites cannot absorb the first-digit obstruction. This closes both quintuple rows.

The argument sharpens the theme of counting a marked missing packet rather than just the total number of sites: Hardy's separate Smith ladder digits and Lagrange's excess-only shift charge suggest retaining what a lower aggregate does not see. The finite census is deliberately used only once, to recover the full reduced 18-site geometry; the failed lift is algebraic. The next cap-six check is the rational (2,3,4) row.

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

const powers=Array.from({length:N},(_,z)=>{let p=1,out=[];for(let j=0;j<=6;j++){out.push([0,p,A(p,p)]);p=M(p,z);}return out;});
const addTable=Array.from({length:N},(_,i)=>Uint16Array.from({length:N},(_,j)=>A(i,j)));
const P2=Uint8Array.from({length:N},(_,i)=>P(i,2)===0),P4=Uint8Array.from({length:N},(_,i)=>P(i,1)===0);
const polys=Array.from({length:3**7},(_,v)=>Array.from({length:7},(_,j)=>Math.floor(v/3**j)%3));
function bank(mask,pred,minDeg){const out=[];for(const f of polys){if(f.slice(minDeg).every(x=>!x))continue;
const s=new Uint16Array(N), h=new Map();
for(let z=0;z<N;z++){let a=0;for(let j=0;j<7;j++)if(f[j])a=addTable[a][powers[z][j][f[j]]];
if(mask[a]){s[z]=a+1;h.set(a,(h.get(a)||0)+1);} }
if(pred(h))out.push({f,s});}
return out;}
const X=bank(P2,h=>(h.get(2)||0)>=3&&[...h].filter(([a,k])=>a!==2&&k>=6).length===2,6);
const Y=bank(P4,h=>[...h.values()].filter(k=>k>=5).length===3,5);
let max=0,count=0;for(const x of X)for(const y of Y){let n=0;for(let z=0;z<N;z++)if(x.s[z]&&y.s[z])n++;max=Math.max(max,n);if(n>=15){if(n!==18)throw Error('intermediate common-site count');count++;}}
if(X.length!==78||Y.length!==210||max!==18||count!==12)throw Error('census');
console.log({X:X.length,Y:Y.length,max,count});

```
