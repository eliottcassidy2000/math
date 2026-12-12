# The common-disc Pollock sextuple cannot terminate with both primitive orders at most eight

**Local exclusion at every depth.** In the marked mixed unramified \((1:3),(1:6)\) profile, at least one of the two primitive orders at the rational sextuple must be **nine or more**. Combined with the aligned degree-eleven bound on the deeper reader, at unequal depths it is the *shallower* reader that requires this larger surplus. This does not exclude all such higher-order sectors and does not prove Pollock.

By [Cauchy's degree-eight pre-integral split exclusion](./cauchy_pollock_two_surplus_no_first_split_degree_eight_20261212.md), if both primitive orders are at most eight, follow the 18 parameters on one common rational disc until the first integral terminal. At that scale \(k\ge1\), the normalized clears on both reads cost at most \(8k\), and both residues have degree at most eight. If the required clearance overshoots the raw observation depth, the exact labels are already impossible. Thus only an actual common-disc terminal remains. The common normalized outer read \(U\) has clearance exactly \(6k\), unit sextic lead and coefficients in degree \(j\ge7\) of valuation at least \((j-6)k\), by the existing exact six-per-outer-level normalization. The source cycles \(A,B,C\) in the packet all have length six. In \(A\) the outer level is rational and chart 2 alternates; in \(B,C\) the outer level alternates between the two quadratic outer levels. For the three exact chart labels use the normalized polynomials reducing to \(H_2=Z^3-Z^2+2\) and \(H_4=Z^3-Z^2+1\).

## One read integral: six digits, each with three parameters

Call the integral read \(J\). The still nonintegral read allows at most eight occupied digits, and each digit is monochromatic for \(J\). The corresponding exact root factors imply that \(\bar J'\) has at least \(18-8=10\) roots counted with multiplicity, so it is zero. Derivative-zero degree at most eight allows degrees zero, three and six; six distinct exact parameters per mark rule out the first two by monic factorization after subtracting a mark. Thus \(\bar J=L^3\) for a genuine quadratic \(L\) over \(\mathbb F_3\).

For clarity, each exact mark polynomial \(J-\mathrm{mark}\) has six exact roots in the packet. Its degree-six reduction is a cube, so the six roots exhaust the capacities of its occupied digits, which are multiples of three. Hence every digit has either three or six points. The divided derivative \(D_J=\overline{J'/3}\) has degree at most seven and nonzero degree-five coefficient. Terms of \(J\) in degree \(\ge10\) are divisible by nine by the clearance cap; the ninth term gives no coefficient of \(D_J\) because \(9/3=3\). A digit with \(m\) points forces multiplicity at least \(m-2\) in \(D_J\): after shifting to a lift, the monic local \(m\)-root factor has coefficient at degree \(i\) divisible by \(3^{m-i}\) for \(i\le m\), so the first \(m-2\) Taylor coefficients of its differentiated product with an integral quotient vanish after division by 3. If there are \(s\) digits of size six, the root multiplicity total is at least \(6+2s\). Thus \(s=0\): there are six triple digits, two per exact \(J\) mark.

### Chart 2 integral

All six digits have degree two. Indeed degree one would receive a whole length-six source cycle, too many points. Degree three or six would give at least three digits with one chart-2 mark, because Frobenius squared fixes the chart-2 labels; there are only two digits per mark. A degree-two orbit of triple digits therefore receives exactly one source cycle. Along that orbit each individual digit contains three copies of one exact outer level, because Frobenius squared fixes the outer levels and each digit receives one whole squared-Frobenius orbit. Consequently \(D_U=\overline{U'/3}\) vanishes at all six digits: first, the six triple factors force \(\bar U'=0\) by the same degree argument; then each local factor forces one divided-derivative root.

The exact sextic normalization makes \(D_U\) of degree at most six, with nonzero coefficient on \(Z^5\). The six digits are exactly the roots of the sextic \(H_2(L)\) (cubing permutes its mark set). Hence \(D_U\) is proportional to \(H_2(L)\), which has zero \(Z^5\) coefficient: \(L^3\) has only exponents divisible by three and the remaining terms have degree at most four. Contradiction.

### Chart 4 integral

Frobenius cycles its marks, so the six digits form two degree-three orbits or one degree-six orbit. A degree-three orbit gets an even number of points per digit from the length-six cycles, impossible for a triple. Thus there is one degree-six orbit. Every digit receives one point from each of \(A,B,C\), in particular a rational outer point and a point from the quadratic outer pair. The three exact outer levels consequently all reduce to the same value \(c\): each quadratic level occurs somewhere alongside the rational one. Thus \(\bar U-c\) is a unit multiple of \(H_4(L)\), the monic-in-its-roots sextic of that orbit up to scale.

Shift by an integral lift of the center of \(L\), so \(L=aZ^2+b\). Then \(\bar J=L^3\) has zero coefficients at degrees five and four, while \(\bar U\) has zero fifth coefficient and **unit fourth coefficient**, from \(-L^2\) in \(H_4(L)\).

Let \(P_4\) and \(P_U\) be the monic polynomials with the exact chart-4 marks and exact normalized outer levels as roots. By [Fermat's common-factor method](./fermat_pollock_quadratic_child_chart_four_first_closed_20261212.md), \(P_4(J)\) and \(P_U(U)\) share the literal monic factor of degree 18 consisting of all 18 exact parameters. This monic division remains valid modulo nine even if roots coalesce. Both compositions have degree at most 18 modulo nine and unit lead: cubes can ignore all corrections divisible by three, and the squares have degree at most 15 since \(J\) has degree at most nine modulo nine and degree six modulo three; the corresponding bounds for \(U\) are seven and six. Therefore the two compositions are equal modulo nine after normalizing their leads. But the \(Z^{16}\) coefficient is zero in \(P_4(J)\) and is \(3U_6^2U_4\ne0\pmod9\) in \(P_U(U)\). Contradiction.

## Simultaneous integral terminal

There are six distinct residue digits in each outer fiber because all six chart pairs there differ. Two reduced outer levels cannot coincide: they would share all six roots of the corresponding residue sextic, while the three outer fibers have different sets of chart-2 labels. Thus all 18 digits are distinct, and the marked source cycles occupy three separate degree-six orbits. In the whole packet there are six copies of every individual label and two of every chart pair.

The exact residue replay below enumerates all \(3^9-3^6=18,954\) possible chart-2 residue polynomials of degrees six to eight. It finds 177 with the correct single-read orbit and marginal counts. Each companion is recovered from nine points and tested on all 18, with its three orbit seed values chosen from the chart-4 marks. There are six rational companions even before imposing the pair counts, and all six have both degrees exactly six with top three coefficients
\[
 (X_6,X_5,X_4;Y_6,Y_5,Y_4)=(2,0,1;1,0,1).
\]
This is an extension of the [shallow-exact residue scan](./cauchy_pollock_shallow_exact_no_common_terminal_20261212.md), with neither residue assumed exact.

Modulo nine \(P_2(X)+P_4(Y)\) then has degree at most 17: the two degree-18 cube contributions cancel, and squares have degree at most 15 since all terms of degree 7–9 are divisible by three and all higher ones by nine at the present scale. Its \(Z^{16}\) coefficient is \(3(2^2\cdot1+1^2\cdot1)=6\pmod9\), from the two triples of degrees \((6,6,4)\); \((6,5,5)\) contributes zero. It is therefore nonzero, but the sum vanishes at the 18 actual points, so it is divisible by their monic degree-18 product modulo nine. Contradiction. No terminal of the degree-eight-capped branch remains.

## Exact finite residue replay


```js
const n=729,pow=[1,3,9,27,81,243],dig=Array.from({length:n},(_,i)=>pow.map(p=>(i/p|0)%3));
const A=Array.from({length:n},()=>new Uint16Array(n)),M=Array.from({length:n},()=>new Uint16Array(n));
const m3=x=>(x%3+3)%3;
for(let a=0;a<n;a++)for(let b=a;b<n;b++){
 let s=0;for(let j=0;j<6;j++)s+=pow[j]*((dig[a][j]+dig[b][j])%3);
 A[a][b]=A[b][a]=s;
 const h=Array(11).fill(0);
 for(let i=0;i<6;i++)for(let j=0;j<6;j++)h[i+j]+=dig[a][i]*dig[b][j];
 for(let j=10;j>=6;j--){h[j-6]+=h[j];h[j-5]-=h[j];}
 let u=0;for(let j=0;j<6;j++)u+=pow[j]*m3(h[j]);
 M[a][b]=M[b][a]=u;
}
const neg=x=>M[2][x],sub=(x,y)=>A[x][neg(y)];
const f=x=>M[x][M[x][x]],ev=(cs,x)=>cs.reduceRight((s,c)=>A[M[s][x]][c],0);
const inv=Array.from({length:n},(_,a)=>M[a].indexOf(1));
if(inv.slice(1).some(i=>i<1))throw Error('not a field');
const seen=new Set(),orbs=[];
for(let x=0;x<n;x++)if(!seen.has(x)){let z=x,o=[];do{seen.add(z);o.push(z);z=f(z)}while(z!==x);if(o.length===6)orbs.push(o)}
const marks=c=>Array.from({length:n},(_,x)=>x).filter(x=>ev([c,0,2,1],x)===0);
const Xmarks=marks(2),Ymarks=marks(1),hist={};let first=0,before=0,after=0;
function interp(xs,ys){
 const a=ys.slice();
 for(let j=1;j<9;j++)for(let i=8;i>=j;i--)a[i]=M[sub(a[i],a[i-1])][inv[sub(xs[i],xs[i-j])]];
 let p=[a[8]];
 for(let i=7;i>=0;i--){const q=Array(p.length+1).fill(0);q[0]=a[i];p.forEach((b,j)=>{q[j]=sub(q[j],M[b][xs[i]]);q[j+1]=A[q[j+1]][b]});p=q;}
 return p;
}
for(let v=3**6;v<3**9;v++){
 let w=v;const P=[];for(let i=0;i<9;i++){P.push(w%3);w=w/3|0}
 const sel=orbs.filter(o=>Xmarks.includes(ev(P,o[0])));if(sel.length!==3)continue;
 const xs=sel.flat(),ys2=xs.map(x=>ev(P,x));
 if(Xmarks.some(y=>ys2.filter(z=>y===z).length!==6))continue;
 first++;
 for(const a of Ymarks)for(const b of Ymarks)for(const c of Ymarks){
  const ys4=[a,b,c].flatMap(v=>{const o=[];for(let i=0;i<6;i++){o.push(v);v=f(v)}return o});
  const Q=interp(xs.slice(0,9),ys4.slice(0,9));
  if(Q.some(x=>x>2)||xs.some((x,i)=>ev(Q,x)!==ys4[i]))continue;
  before++;
  if(Xmarks.some(a=>Ymarks.some(b=>ys4.filter((z,i)=>z===b&&ys2[i]===a).length!==2)))continue;
  after++;const deg=z=>z.findLastIndex(Boolean);
  const tag=[deg(P),deg(Q),P[6],P[5],P[4],Q[6],Q[5],Q[4]].join(',');
  hist[tag]=(hist[tag]||0)+1;
 }
}
if(orbs.length!==116||first!==177||before!==6||after!==6||JSON.stringify(hist)!=='{"6,6,2,0,1,1,0,1":6}')throw Error('unexpected residue output');
console.log({orbits:orbs.length,first,before,after,hist});
```
