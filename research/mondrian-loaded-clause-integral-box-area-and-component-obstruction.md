# Removing the fractional tight-box area, and the stricter component test

The [2,985-tile loaded exact-one clause](https://github.com/eliottcassidy2000/math/blob/188d3591d3e6b78f4b901ce8bf80dcbedf1e9472/research/mondrian-equal-area-loaded-exact-one-stepped-gadget.md) has a tight-box area obstruction quantified by [Shannon](https://github.com/eliottcassidy2000/math/blob/2b656307062d340011b439d043f357b4e203754b/research/mondrian-loaded-gadget-collision-spectrum-and-tight-square-obstruction.md). A different compensating load makes the total tight-box area integral **without refinement**, while retaining the exact rational gate. However, the natural placement still separates its complement into disconnected regions of fractional area. This identifies the actual remaining geometry more sharply than the first area obstruction.

## Split the compensator into two unit-area edges

Keep the same adder and clause. Replace the weight-42 edge to port 289 by two unit-area edges to 47 and 52. At the accepted seam \(u=37\), their combined current \(1/10+1/15=1/6\) equals the clause load, so \(x=31,u=37\) is still a solution. All false settings remain irrational: the eliminated primitive polynomial, of degree 14,16,14 for Boolean sum 0,2,3, has no projective residue root at 53,61,43 respectively. This is the same check as before with the two new rational terms; no choice of refining grid can bypass it.

The ladder modules on the original adder edges retain their previous orientation. The two new unit tiles have heights 10 and 15, and the modular replay checks all 2,945 oriented heights are distinct. It also checks the pair products against the stretch \(76/(313/4)=304/313\) modulo the same certificate prime, so stretching the tight box to a square creates **no** congruence collisions. This is a local placement with externally supplied ports, not a full tiling of that square.

In the accepted case, the ports of the true bit are 20 and 76, so the box still reaches height 76, above the new compensators. At \(u\) the three non-clause groups on the lower side have total widths
\[
    2(333)/37=18,\qquad (333+75)/17=24,\qquad 396/11=36.
\]
The lower clause adds width \(1/6\) and its separate neighboring arm adds \(1/12\) to the box extent. Thus the width remains \(313/4\) and the tight bounding box contains \(76(313/4)=5947\) unit areas. The gadget occupies 2945, leaving exactly **3002** units of area overall. The square-making affine stretch scales every unit tile and box by the same area factor, so the count in tile units is unchanged.

## Why the natural tight closure still cannot be filled

Order the other lower arms of \(u\) by decreasing lower endpoint after the shared clause arm. Below height 27 the occupied cross-sections run to the right side of the box. From height 27 to 43 the union fills the box's complete width: below 31 the incoming clause tile joins the other arms; up to 37 its two successors do; up to 43 every outgoing adder and compensator arm is still present, along with the separate clause arm. Consequently the complement below 27 cannot communicate inside the box with the complement above 43. Its total area is
\[
 \frac{313}{4}\cdot27
 -\bigl(18\cdot27+24\cdot7+36\cdot1\bigr)
 =\frac{5691}{4}.
\]
That is not an integer number of tiles. So an integer total complement area is necessary but insufficient, for any filler shapes of the same area. A successful next construction must remove the full-width separating band, add a side corridor, or change the local distribution of tile area across the separator. The port count and the rational gate do not forbid those modifications.

## Verification

Use the same pinned seed heights, inverse/reversal recurrence, and loaded star elimination as in the earlier paper. The following replay retains both the new terminal charges and the square-stretch collision check.

~~~js
{

const add=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]??0n)+(b[i]??0n));
const mul=(a,b)=>{const c=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];return c;};
const sc=(a,b)=>a.map(x=>x*b),gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const mod=(x,p)=>(x%p+p)%p;
function poly(s){
 const A=new Map(); const b=(q,w)=>A.set(q,(A.get(q)??0n)+BigInt(w));
 for(let j=0;j<3;j++){const v=j<s?20:0;b(v,-333);b(v+56,-333);}
 b(26,-396);b(50,-396);b(20,-75);b(56,-75);b(47,-1);b(52,-1);
 const ps=[...A.keys()];const D=ps.reduce((r,q)=>mul(r,[-BigInt(q),1n]),[1n]);
 const N=ps.reduce((r,q)=>add(r,sc(ps.filter(x=>x!==q).reduce((v,y)=>mul(v,[-BigInt(y),1n]),[1n]),A.get(q))),[0n]);
 const X=add(mul([-27n,1n],N),sc(D,-1n));
 let P=add(add(sc(mul(X,X),3n),sc(mul([-11n,1n],mul(N,X)),-2n)),sc(mul([-27n,1n],mul(N,N)),16n));
 const d=P.reduce(gcd,0n);P=P.map(a=>a/d);while(P.at(-1)===0n)P.pop();
 return P;
}
const prime=p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;};
const val=(P,x,p)=>P.reduceRight((a,b)=>mod(a*x+b,p),0n);

for(const [s,p] of [[0,53n],[2,61n],[3,43n]]){
 const a=poly(s);if(a.at(-1)%p===0n)throw Error('point at infinity');
 for(let x=0n;x<p;x++)if(val(a,x,p)===0n)throw Error('false input residue');
}

}
{
const seeds=[[715545600,1366041600],[374809600,1366041600],[357772800,1366041600],[345893625,1366041600],[337328640,1366041600],[321995520,1366041600],[314448750,1366041600],[306662400,1366041600],[295162560,1366041600],[293485500,1366041600],[292723200,1366041600],[281746080,1366041600],[268329600,1366041600],[266805000,1366041600],[256132800,1366041600],[245968800,1366041600],[234788400,1366041600],[223608000,1366041600],[220114125,1366041600],[213444000,1366041600],[200103750,1366041600],[184476600,1366041600],[167706000,1366041600],[161417025,1366041600],[146742750,1366041600],[125779500,1366041600],[114345000,1366041600],[73371375,1366041600],[66701250,1366041600],[61492200,1366041600],[55902000,1366041600],[49193760,1366041600],[46957680,1366041600],[44721600,1366041600],[42688800,1366041600],[42166080,1366041600],[40249440,1366041600],[38332800,1366041600],[37480960,1366041600],[36590400,1366041600],[35777280,1366041600],[34073600,1366041600]];

const P=(1n<<61n)-1n,C=new Map([[1,1n]]);
function inv(a){if(C.has(a))return C.get(a);let s=1n,v=BigInt(a);
 for(let e=P-2n;e;e>>=1n){if(e&1n)s=s*v%P;v=v*v%P;}C.set(a,s);return s;}
const mul=(a,b)=>a*b%P,frac=(a,b)=>[mul(BigInt(a),inv(b)),mul(BigInt(b),inv(a))];
const mods=[[333,37],[333,19],[333,37],[333,19],[333,17],[333,39],[396,11],[396,13],[75,17],[75,19],[1,4],[1,6],[1,12],[1,10],[1,15]];
function heights(n){ if(n===1)return [[1n],[1n]];
 const B=inv(n),A=[[],[]];let p=1n,q=1n,sg=0;
 function put([h,j]){const D=sg?[j,h]:[h,j];A[0].push(mul(p,D[0]));A[1].push(mul(B,mul(q,D[1])));}
 for(let m=n;m>42;m-=3){
  const c=[mul(mul(BigInt(m-1),inv(m-2)),inv(m)),mul(mul(BigInt(m-2),BigInt(m)),inv(m-1))];
  for(const h of [[inv(m),BigInt(m)],c,frac(m-1,m)])put(h);
  p=mul(p,c[sg]);q=mul(q,c[1-sg]);sg=1-sg;
 }
 for(const [a,b] of seeds)put(frac(a,b));
 return A;
}
function trial(L){
 const buf=new Map();const S=mods.map(([w,d])=>{
   if(!buf.has(w))buf.set(w,heights(w*L));
   return buf.get(w).map(A=>new Set(A.map(h=>mul(h,BigInt(d)))));
 });
 const bad=[];
 for(let i=0;i<S.length;i++){
  for(let a=0;a<2;a++)if(S[i][a].size!==mods[i][0]*L)bad.push([i,a,i,a]);
  for(let j=i+1;j<S.length;j++)for(let a=0;a<2;a++)for(let b=0;b<2;b++){
   let z=S[i][a],w=S[j][b];if(z.size>w.size)[z,w]=[w,z];
   for(const x of z)if(w.has(x)){bad.push([i,a,j,b]);break;}
  }
 }
 let ts=-1;
 for(let t=0;t<1<<S.length;t++)if(bad.every(([i,a,j,b])=>((t>>i&1)!==a)||((t>>j&1)!==b))){ts=t;break;}
 return {L,ts,bad:bad.length,bad10:bad.filter(a=>a[0]>=10)};
}


const m=trial(1);if(m.ts!==3)throw Error('distinct orientations');
const all=mods.flatMap(([k,h],i)=>heights(k)[m.ts>>i&1].map(x=>mul(x,BigInt(h))));
const bank=new Set(all),target=frac(76*4,313)[0];let conflicts=0;
for(const x of all){let y=1n,v=x; for(let e=P-2n;e;e>>=1n){if(e&1n)y=y*v%P;v=v*v%P;}if(bank.has(mul(target,y)))conflicts++;}
if(all.length!==2945||conflicts)throw Error('square stretch congruence');

}
~~~
