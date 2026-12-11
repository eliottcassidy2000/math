# The next nonlinear deck read sees squared-position differences, but converse merging erases it

Use the closing-seam Thue–Morse switch construction of the [linear ladder](rule30_closing_seam_induced_deck_switch_moment_ladder_20261211.md) and [first nonlinear pair-gap read](rule30_closing_seam_first_nonlinear_deck_pair_gap_20261211.md). Let \(n\ge1\) denote the block level, \(D=n+3\), \(\lambda=3\cdot2^n\), and \(\gamma=3^n2^{n(n-1)/2}\). Write \(e_i\) for the switch choices, \(M_j=\sum_i e_i\binom{i}{j}\), and \(G=\sum_{i<j}(j-i)e_ie_j\). Define the new statistic
\[
 H_2(e)=\sum_{i<j}(j^2-i^2)e_i e_j .
\]

Suppose two switch words have the same \(M_0,\ldots,M_{D+1}\) and \(G\), so their **ordinary** induced decks agree through \(2D+1\). At size \(2D+2\) the ordinary deck agrees if and only if both \(M_{D+2}\) and \(H_2\) agree. The difference of the single motif
\[
 C_3 \to \mathrm{Tr}_n \to C_3 \to \mathrm{Tr}_{n+2}
\]
is exactly \(\lambda^2\gamma^2\Delta H_2/4\), with \(\Delta\) denoting first word minus second. In contrast, *every* converse-merged count at this size agrees automatically under the lower equalities: both new contributions are reversal-odd. This is a one-layer result, not a claim about all later merged decks.

## Track the second-order placement around the two switched blocks

Let \(A\) be the reference block descriptor with linear term \(\lambda X\) and constant 1. The difference of replacement descriptors has leading term \(L=\gamma \mathcal R_X^n(C-T)\) of degree \(D\), where \(\mathcal R_X(Z)=ZX-XZ\). Two switches \(i<j\) contribute in contexts with lengths
\[
 p=i,\qquad m=j-i-1,\qquad r=t-1-j
\]
for \(t\) total blocks. No three-switch contribution reaches degree \(2D+2\), since \(3D>2D+2\). Contributions involving one context block of degree two, or one linear context and a higher replacement term, depend only on the already matched totals of \(p,m,r\). Those totals are determined by \(M_0,M_1,G\).

For two linear contexts, the coefficients are the pair sums of \(\binom p2,\binom m2,\binom r2,pm,pr,mr\), weighted by \(e_i e_j\) and multiplied by \(\lambda^2\). Put \(S=i+j\) and \(b=j-i\). Both \(\sum_{i<j} S^2e_i e_j\) and \(\sum_{i<j} b^2e_i e_j\) are determined by \(M_0,M_1,M_2\): expand the squares and use \(\sum_{i<j}ij e_i e_j=((\sum i e_i)^2-\sum i^2e_i)/2\). Only \(\sum_{i<j}Sb\,e_i e_j=H_2\) can differ. From \(p=(S-b)/2,\ m=b-1,\ r=t-1-(S+b)/2\) we get the coefficient difference
\[
 \frac{\lambda^2\Delta H_2}{4}
 \big(L^2X^2-X^2L^2+2XLXL-2LXLX\big).
\]
The word \(CX^nCX^{n+2}\) occurs only in \(L^2X^2\), with coefficient \(\gamma^2\): terms beginning with \(X\) cannot contribute, and the middle \(X\) in \(LXLX\) would make the gap too long. This word contributes to the specified genuine two-cycle motif. A one-switch term has at most one full cycle symbol here: its first surviving expression is proportional to \(\mathcal R_X^{D+2}(L)\), with scalar \(M_{D+2}\). For instance, to see this term directly, write a single replacement as \((\mathrm{Ad}\,A)^i(\delta) A^{t-1}\); the binomial expansion in \(\mathrm{Ad}\,A-\mathrm{id}\) kills the lower moments, and every difference contributes a leading commutator with \(\lambda X\). After detecting \(H_2\), if its difference vanishes the single-cycle tail detects \(M_{D+2}\). Common endpoint selections cannot change a first difference since they consume vertices and leave a strictly smaller interior degree.

Under descriptor reversal \(X,C,T\) are fixed and \(L\) acquires \((-1)^n\). The displayed two-switch polynomial changes sign, and the surviving one-switch term has sign \((-1)^{n+D+2}=-1\) as well. In the marked interior there is no additional label. Summing each ordinary motif with its converse kills the whole first contrast, proving the claimed merged equality.

## Explicit witnesses whose linear moments and first nonlinear read all tie

Take complementary Thue–Morse words of length \(2^R\) for odd \(R\ge D+3\) and place them on even indices \(0,2,\ldots,T_0\) where \(T_0=2(2^R-1)\). Their signed difference \(d_i\) kills every polynomial moment through degree \(D+2\). Set odd indices to zero except for **two common switches**, at 1 and \(T_0-1\).

Before adding the common switches, both \(\Delta G\) and \(\Delta H_2\) vanish. The difference of the two complementary pair indicators is \((d_i+d_j)/2\). Summing the distances from a fixed even index to the other even indices gives a polynomial of degree at most two, and summing the absolute squared-position differences gives a polynomial of degree at most three (split the sum at that index). Those sums cancel against \(d_i\). Adding one common switch \(x\) contributes \(\sum_i|i-x|d_i\) to the gap difference and \(\sum_i|i^2-x^2|d_i\) to the second difference. At \(x=1\) both sums are \(2d_0\): on the lattice they coincide with \(i-1\) and \(i^2-1\), respectively, except at \(i=0\). Since \(R\) is odd, reflection \(i\mapsto T_0-i\) negates \(d_i\). It therefore makes the reflected switch contribute \(-2d_0\) to \(\Delta G\). For squared-position differences, reflection replaces \(|i^2-x^2|\) by \(2T_0|i-x|-|i^2-x^2|\). Thus the two common switches together contribute \(-4(T_0-1)d_0\) to \(\Delta H_2\), which is nonzero. They do not change the linear contrasts.

The level-one ordinary motif difference is \(81{,}972\) at size ten; its converse has the opposite difference. The replay multiplies all 1,170 truncated descriptor terms independently there, checks equality of the merged terms and earlier ordinary terms, and verifies the moment construction at levels 1 to 5.

~~~js
function table(w,D){
 let a=new Map([["",1n]]);
 for(const b of w){
  let c=new Map(a);
  for(const [k,v] of a){
   const n=Array.from(k).reduce((z,x)=>z+({x:1,y:2,t:3,c:3})[x],0);
   for(const [x,d,h] of [["x",1,3n],["y",2,3n],[b==="1"?"c":"t",3,1n]])
    if(n+d<=D)c.set(k+x,(c.get(k+x)??0n)+h*v);
  }
  a=c;
 }
 return a;
}
const deg=k=>Array.from(k).reduce((z,x)=>z+({x:1,y:2,t:3,c:3})[x],0);
function pair(n){let a="0",b="1";while(n--)[a,b]=[a+b,b+a];return [a,b];}
function bin(i,j){if(i<j)return 0n;let z=1n;for(let k=1;k<=j;k++)z=z*BigInt(i-k+1)/BigInt(k);return z;}
function M(e,j){return Array.from(e).reduce((s,b,i)=>s+(b==="1"?bin(i,j):0n),0n);}
function G(e){let sum=0,w=0,z=0;for(let i=0;i<e.length;i++)if(e[i]==="1"){sum+=w*i-z;z+=i;w++;}return sum;}

function H(e){let h=0,w=0,z=0;for(let i=0;i<e.length;i++)if(e[i]==="1"){h+=w*i*i-z;z+=i*i;w++;}return h;}
function test(n){
 const D=n+3,R=(D+3)|1;
 const [r,s]=pair(R),T=2*(r.length-1);
 const make=a=>Array.from(a,(b,i)=>b+(i===0||i===a.length-2?"1":"0")).join("");
 const e=make(r),f=make(s);
 for(let j=0;j<=D+2;j++)if(M(e,j)!==M(f,j))throw Error("moments");
 if(G(e)!==G(f)||Math.abs(H(e)-H(f))!==4*(T-1))throw Error("nonlinear statistic");
 return [e,f,H(e)-H(f)];
}
const [e,f,h]=test(1),D=4,[a,b]=pair(1),word=s=>"0"+Array.from(s,x=>[a,b][+x]).join("")+"1";
const P=table(word(e),10),Q=table(word(f),10), keys=new Set([...P.keys(),...Q.keys()]);
const delta=k=>(P.get(k)??0n)-(Q.get(k)??0n);
for(const k of keys){
 if(deg(k)<10&&delta(k))throw Error("early");
 if(delta(k)+delta(k.split("").reverse().join("")))throw Error("merged");
}
if(delta("cxcxxx")!==81n*BigInt(h))throw Error("target motif");
for(let n=2;n<=5;n++)test(n);
text({h,ordinary:String(delta("cxcxxx")),terms:keys.size});
~~~
