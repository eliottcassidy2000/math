# No simultaneous common-disc terminal even at primitive Pollock orders nine or ten

**Local result.** In the marked unramified mixed \((1:3),(1:6)\) Pollock profile, neither of the higher-order readers can lead to simultaneous integral clearance while the 18 parameters still lie on a common rational disc. This covers all primitive orders through ten, not only the degree-eight cap. Earlier mixed terminals and higher-order pre-integral splits are not addressed.

Use the [packet inventory](./cauchy_pollock_rational_triple_sextuple_exact_primitive_all_depth_20261212.md) and the [degree-eight terminal analysis](./nemenyi_pollock_mixed_sextuple_both_order_eight_closed_20261212.md). The individual primitive cap is ten at the sextuple; at unequal raw depths \(b_2,b_4\) the deeper cap is eight by the aligned degree-eleven bound. On the common disc at scale \(k\ge1\), simultaneously integral normalized chart reads \(X,Y\) are integral with residue degree at most ten and actual clearances \(b_2,b_4\). Let \(U\) be the normalized outer read, with unit sextic lead and exact clearance \(6k\).

## The outer fibers remove all nonsixth-degree residues

The 18 occupied digits are distinct: each exact outer level carries six distinct marked pairs, and two coinciding reduced outer levels would give the same six roots of a sextic although their chart-2 mark sets differ. Thus the three source cycles map injectively onto three full degree-six residue orbits.

The attached audit works over \(\mathbb F_{3^6}\). Scan all \(3^{11}-3^6=176,418\) possible rational chart-2 residues of degrees 6–10. Of these, 1017 have the required three orbits and chart-2 marginals. For each, choose the three chart-4 orbit seeds in its marked cubic, interpolate in degree at most ten on eleven distinct points, then check rational coefficients and all 18 evaluations. There are 36 companions even after enforcing the marked pair counts: six of degrees \((6,6)\), six of \((7,9)\), and 24 of \((10,10)\).

Now assign an outer label to each orbit seed, enforcing the Frobenius action that fixes the rational outer label and swaps the other two. Require six distinct marked pairs per fiber, two chart-2 labels per fiber with the three pairs all different, and no rational chart-2 mark on the rational outer fiber. These are necessary conditions from the source cycles. Most importantly, take the three monic six-root polynomials; their entire nonconstant coefficient lists must agree, because each is \((\bar U-\text{level})/\bar U_6\). This extra outer-fiber condition kills *all* 30 nonsixth-degree candidates. Only three pairs survive, with 12 compatible assignments in the replay. All give
\[
 (\bar X_6,\bar X_5,\bar X_4)=(2,0,1),\quad
 (\bar Y_6,\bar Y_5,\bar Y_4)=(1,0,1),\quad
 \bar U_5=0,\qquad \bar U_4/\bar U_6=2 .
\]

## Comparing each read to the outer factor closes the degree-ten loophole

Because \(\bar X,\bar Y\) are sextic and the primitive cap is ten, each reader's clearance is \(\le10k-1\). At exact primitive order ten a clearance \(10k\) would make the tenth coefficient a unit, while at order at most nine the bound \(9k\) already suffices. Hence degree \(\ge11\) terms of each read vanish modulo nine. A degree-ten term can survive at valuation one, so the previous degree-eight proof, using the *sum* of marked companions, does not directly apply.

Instead compare the exact compositions \(P_2(X),P_4(Y),P_U(U)\) **separately**. Here each \(P\) is the monic cubic of the respective exact marks or levels. These three polynomials share the literal monic degree-18 product of the marked parameters. Modulo nine each has degree at most 18 with a unit lead: in cube terms, corrections divisible by three disappear, and the square terms have degree at most 16 since the high-high products vanish modulo nine. The exact sextic normalization implies \(U\) has degree at most seven modulo nine. Thus all three compositions are equal modulo nine after normalizing their leads.

At a chart with leading sextic coefficient \(a_6\), write \(a_{10}=3e\). The coefficient on \(Z^{16}\) of its monic-normalized composition, divided by three and reduced modulo three, is
\[
 \bar a_4/\bar a_6 +\bar e .
\]
Indeed the cube contributes \(3a_6^2 a_4\) (the alternative with \(a_5^2\) vanishes), and the square contributes \(-2a_6a_{10}\) since the exact marked cubic's second coefficient reduces to \(-1\). The outer composition gives \(2\), with no tenth coefficient. Inserting the residue bands forces
\[
 X_{10}\equiv0\pmod9,\qquad Y_{10}\equiv3\pmod9.
\]

The second condition forces chart 4 primitive order ten and \(b_4=10k-1\): at order at most nine its raw depth is at most \(9k\), and equality \(9k\) when \(k=1\) would leave a unit ninth coefficient, contrary to residue degree six. At primitive order ten the unscaled tenth Hasse coefficient is a unit, so the valuation of \(Y_{10}\) is exactly \(10k-b_4\). If the raw depths differ, chart 4 must be shallower, since only the shallower read can exceed primitive order eight. But then \(b_2>b_4=10k-1>8k\), impossible for the deeper read. If they agree, \(b_2=10k-1\) similarly forces primitive order ten for chart 2 and \(v_3(X_{10})=1\), contrary to \(X_{10}\equiv0\pmod9\). This exhausts simultaneous common-disc terminals.

## Exact replay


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
const Xmarks=marks(2),Ymarks=marks(1),hist={},outer={},outerPairs={};let first=0,before=0,after=0;
function interp(xs,ys){
 const a=ys.slice();
 for(let j=1;j<11;j++)for(let i=10;i>=j;i--)a[i]=M[sub(a[i],a[i-1])][inv[sub(xs[i],xs[i-j])]];
 let p=[a[10]];
 for(let i=9;i>=0;i--){const q=Array(p.length+1).fill(0);q[0]=a[i];p.forEach((b,j)=>{q[j]=sub(q[j],M[b][xs[i]]);q[j+1]=A[q[j+1]][b]});p=q;}
 return p;
}
for(let v=3**6;v<3**11;v++){
 let w=v;const P=[];for(let i=0;i<11;i++){P.push(w%3);w=w/3|0}
 const sel=orbs.filter(o=>Xmarks.includes(ev(P,o[0])));if(sel.length!==3)continue;
 const xs=sel.flat(),ys2=xs.map(x=>ev(P,x));
 if(Xmarks.some(y=>ys2.filter(z=>y===z).length!==6))continue;
 first++;
 for(const a of Ymarks)for(const b of Ymarks)for(const c of Ymarks){
  const ys4=[a,b,c].flatMap(v=>{const o=[];for(let i=0;i<6;i++){o.push(v);v=f(v)}return o});
  const Q=interp(xs.slice(0,11),ys4.slice(0,11));
  if(Q.some(x=>x>2)||xs.some((x,i)=>ev(Q,x)!==ys4[i]))continue;
  before++;
  if(Xmarks.some(a=>Ymarks.some(b=>ys4.filter((z,i)=>z===b&&ys2[i]===a).length!==2)))continue;
  after++;const deg=z=>z.findLastIndex(Boolean);
  const lhs=[deg(P),deg(Q)].join(',');
  let ok=0;
  const nonconstant=(xs)=>{
   let h=[1];
   for(const x of xs){
    const q=Array(h.length+1).fill(0);
    for(let j=0;j<h.length;j++){q[j]=sub(q[j],M[x][h[j]]);q[j+1]=A[q[j+1]][h[j]];}
    h=q;
   }
   return h.slice(1).join(',');
  };
  for(let u=0;u<27;u++){
   const L=[u%3,((u/3)|0)%3,(u/9)|0];
   const groups=[[],[],[]],idx=[[],[],[]];
   for(let i=0;i<18;i++){
    let j=L[i/6|0];if(j&&i%2)j=3-j;groups[j].push(xs[i]);idx[j].push(i);
   }
   if(groups.some(x=>x.length!==6))continue;
   if(idx[0].some(i=>ys2[i]===2))continue;
   const distinct=idx.map(g=>new Set(g.map(i=>ys2[i]+n*ys4[i])).size);
   if(distinct.some(s=>s!==6))continue;
   const marks=idx.map(g=>[...new Set(g.map(i=>ys2[i]))].sort().join(','));
   if(idx.some(g=>new Set(g.map(i=>ys2[i])).size!==2)||new Set(marks).size!==3)continue;
   if(new Set(groups.map(nonconstant)).size!==1)continue;
   const uc=nonconstant(groups[0]).split(',').map(Number);
   if(lhs!=='6,6'||String(P.slice(4,7))!=='1,0,2'||String(Q.slice(4,7))!=='1,0,1'||uc[3]!==2||uc[4]!==0||uc[5]!==1)throw Error('unexpected marked band');
   ok++;
  }
  if(ok)outer[lhs]=(outer[lhs]||0)+ok;
  outerPairs[lhs]=(outerPairs[lhs]||0)+Number(ok>0);
  const tag=[deg(P),deg(Q),P[6],P[5],P[4],Q[6],Q[5],Q[4]].join(',');
  hist[tag]=(hist[tag]||0)+1;
 }
}
if(orbs.length!==116||first!==1017||before!==36||after!==36||JSON.stringify(outer)!=='{"6,6":12}'||JSON.stringify(outerPairs)!=='{"6,6":3,"7,9":0,"10,10":0}')throw Error('unexpected audit count');
console.log({orbits:orbs.length,first,before,after,outer,outerPairs});
```
