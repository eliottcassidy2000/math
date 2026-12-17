# Sharp ten-column cut even when the compensators can change

[Euler's optimal cuts](https://github.com/eliottcassidy2000/math/blob/8a9679df8f1aee08004eebe8a785b43b6bdea2ea/research/mondrian-loaded-clause-minimal-ten-column-closure.md) gave a 105,481-tile square while holding the two compensator drops at 10 and 15. The same count is optimal even if the compensation may use **any finite number of unit-area upper tiles of distinct integer drops**, with the fixed remaining clause/adder and whole-column ladder fillers of at least 42 tiles. At that minimum, the only possible drop sets are \(\{10,15\}\) and \(\{9,18\}\). Both can be used, with the same outer box.

## The short arithmetic filter

Keep accepted height \(u=37\), hidden height \(31\), and load \(1/6\). If the compensator drops are \(d_i>0\), exact cancellation is \(\sum_i 1/d_i=1/6\). The \(d_i\) must be distinct; none can equal the height of any of the three unit-area clause tiles, namely 4,6,12. Positivity excludes all \(d_i<6\) outright.

Let \(S=H-37\) be the upper cut measured from the accepted adder. The complement column above a compensator of drop \(d\) has width \(1/d\) and count \(S/d-1\). Thus \(d\mid S\), \(43d\le S\), and the existence of even one compensator forces \(S\) integral, even if rational cut positions were allowed. The fixed height-76 and height-50 fillers require \(H\equiv11\bmod13\), and the fixed clause arm ending at 43 requires \(H\equiv7\bmod12\). Hence
\[
                 S=78+156j .
\]
For \(S<1170\), the permitted divisor sets after \(d\ge7,\ d\ne12,\ 43d\le S\) are empty for 78,234,390, then \(\{7\}\), \(\{9,13\}\), \(\{11,13\}\), and \(\{13\}\). None has a subset with reciprocal sum \(1/6\). At \(S=1170\) the permitted set is \(\{9,10,13,15,18,26\}\), and exact subset summation gives only \(\{10,15\},\{9,18\}\). This test covers any number of unit compensator tiles, not just two. The lower cut bound \(L\le -141\) remains as before, from the \(1/4\)-width column's 42 pieces. Thus the model's lower bound is \((1207+141)\cdot313/4=105481\).

## The alternate optimum is realizable

For drops 9 and 18 use unit edges ending at 46 and 55. They cancel at the accepted setting since \(1/9+1/18=1/6\). The false-setting output polynomials at sums 0, 2 and 3 have projective root vetoes mod 53, 41 and 41 respectively. These are rational, not merely integer-grid, vetoes. The two affected upper filler columns now need 129 and 64 tiles. The remaining column counts are unchanged. The complete shape certificate accepts orientation mask 189, after the same square-making stretch as before. This is a second attained compensator profile at the same model optimum.

The algorithms below use the same scalar elimination and module dimensions as the [loaded clause proof](https://github.com/eliottcassidy2000/math/blob/356141dc469cb4ff4864d54efd367509708417b9/research/mondrian-loaded-clause-integral-box-area-and-component-obstruction.md) and the [original vertical closure](https://github.com/eliottcassidy2000/math/blob/596d9d4ae44aa1fef60d7a3e004b4cb49a5180b4/research/mondrian-loaded-exact-one-closed-square-by-vertical-padding.md).

~~~js
{
 for(let S=78;S<=1170;S+=156){
  const D=[];
  for(let d=7;43*d<=S;d++)if(S%d===0&&d!==12)D.push(d);
  const sums=[];
  for(let m=0;m<2**D.length;m++){
   const A=D.filter((_,i)=>m>>i&1);
   if(A.reduce((s,d)=>s+S/d,0)===S/6)sums.push(A.join());
  }
  const expected=S===1170?'10,15|9,18':'';
  if(sums.sort().join('|')!==expected)throw Error('compensator minimum');
 }
}
{

const add=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]??0n)+(b[i]??0n));
const mul=(a,b)=>{const c=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];return c;};
const sc=(a,b)=>a.map(x=>x*b),gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const mod=(x,p)=>(x%p+p)%p;
function poly(s){
 const A=new Map(); const b=(q,w)=>A.set(q,(A.get(q)??0n)+BigInt(w));
 for(let j=0;j<3;j++){const v=j<s?20:0;b(v,-333);b(v+56,-333);}
 b(26,-396);b(50,-396);b(20,-75);b(56,-75);b(46,-1);b(55,-1);
 const ps=[...A.keys()];const D=ps.reduce((r,q)=>mul(r,[-BigInt(q),1n]),[1n]);
 const N=ps.reduce((r,q)=>add(r,sc(ps.filter(x=>x!==q).reduce((v,y)=>mul(v,[-BigInt(y),1n]),[1n]),A.get(q))),[0n]);
 const X=add(mul([-27n,1n],N),sc(D,-1n));
 let P=add(add(sc(mul(X,X),3n),sc(mul([-11n,1n],mul(N,X)),-2n)),sc(mul([-27n,1n],mul(N,N)),16n));
 const d=P.reduce(gcd,0n);P=P.map(a=>a/d);while(P.at(-1)===0n)P.pop();
 return P;
}
const prime=p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;};
const val=(P,x,p)=>P.reduceRight((a,b)=>mod(a*x+b,p),0n);

 for(const [s,n] of [[0,53n],[2,41n],[3,41n]]){
  const P=poly(s);
  if(P.at(-1)%n===0n)throw Error('infinite residue');
  for(let x=0n;x<n;x++)if(val(P,x,n)===0n)throw Error('affine residue');
 }
}
{
const seeds=[[715545600,1366041600],[374809600,1366041600],[357772800,1366041600],[345893625,1366041600],[337328640,1366041600],[321995520,1366041600],[314448750,1366041600],[306662400,1366041600],[295162560,1366041600],[293485500,1366041600],[292723200,1366041600],[281746080,1366041600],[268329600,1366041600],[266805000,1366041600],[256132800,1366041600],[245968800,1366041600],[234788400,1366041600],[223608000,1366041600],[220114125,1366041600],[213444000,1366041600],[200103750,1366041600],[184476600,1366041600],[167706000,1366041600],[161417025,1366041600],[146742750,1366041600],[125779500,1366041600],[114345000,1366041600],[73371375,1366041600],[66701250,1366041600],[61492200,1366041600],[55902000,1366041600],[49193760,1366041600],[46957680,1366041600],[44721600,1366041600],[42688800,1366041600],[42166080,1366041600],[40249440,1366041600],[38332800,1366041600],[37480960,1366041600],[36590400,1366041600],[35777280,1366041600],[34073600,1366041600]];

const P=(1n<<61n)-1n,C=new Map([[1,1n]]);
function inv(a){if(C.has(a))return C.get(a);let s=1n,v=BigInt(a);
 for(let e=P-2n;e;e>>=1n){if(e&1n)s=s*v%P;v=v*v%P;}C.set(a,s);return s;}
const mul=(a,b)=>a*b%P,frac=(a,b)=>[mul(BigInt(a),inv(b)),mul(BigInt(b),inv(a))];
const mods=[[333,37],[333,19],[333,37],[333,19],[333,17],[333,39],[396,11],[396,13],[75,17],[75,19],[1,4],[1,6],[1,12],[1,9],[1,18]];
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

function heightsOne(n){
 const B=inv(n),A=[[],[]];let p=1n,q=1n,sg=0;
 function put([h,j]){const D=sg?[j,h]:[h,j];A[0].push(mul(p,D[0]));A[1].push(mul(B,mul(q,D[1])));}
 for(let m=n;m>42;m--){
  const c=[inv(m),BigInt(m)];
  put(c);p=mul(p,c[sg]);q=mul(q,c[1-sg]);sg=1-sg;
 }
 for(const [a,b] of seeds)put(frac(a,b));return A;
}
function inverseAll(A){
 const a=Array.from(A),b=[1n];for(const x of a)b.push(mul(b.at(-1),x));
 let w=1n,v=b.at(-1);for(let e=P-2n;e;e>>=1n){if(e&1n)w=mul(w,v);v=mul(v,v);}
 const c=[];for(let i=a.length-1;i>=0;i--){c.push(mul(w,b[i]));w=mul(w,a[i]);}return c;
}
function filler(H,L){
 const rects=[[111,13,H-76],[39,1,H-56],[396,13,H-50],[1,18,H-55],[1,9,H-46],[1,12,H-43],[1,4,27-L],[36,1,26-L],[24,1,20-L],[18,1,-L]];
 const fillers=rects.map(([a,b,h])=>[a*h/b,h]);if(fillers.some(([k])=>!Number.isInteger(k)||k<42))throw fillers;
 const scale=frac(4*(H-L),313)[0],fixed=new Set();
 mods.forEach(([k,h],i)=>{const A=heights(k)[(3>>i)&1];for(const x of A)fixed.add(mul(x,BigInt(h)));});
 const reciprocal=A=>new Set(inverseAll(A).map(x=>mul(x,scale)));
 const both=(A,B)=>{let a=A,b=B;if(a.size>b.size)[a,b]=[b,a];for(const x of a)if(b.has(x))return true;return false;};
 if(both(fixed,reciprocal(fixed)))return {H,L,fixed:true};
 const F=fillers.map(([k,h])=>heightsOne(k).map(A=>new Set(A.map(x=>mul(x,BigInt(h))))));
 const G=F.map(R=>R.map(reciprocal));
 const bad=[];
 for(let i=0;i<F.length;i++)for(let a=0;a<2;a++){
   if(F[i][a].size!==fillers[i][0]||both(F[i][a],fixed)||both(F[i][a],reciprocal(fixed)))bad.push([i,a,i,a]);
   for(let j=i;j<F.length;j++)for(let b=0;b<2;b++){
      if(i===j&&a!==b)continue;
      if((i!==j&&both(F[i][a],F[j][b]))||both(F[i][a],G[j][b]))bad.push([i,a,j,b]);
   }
 }
 let bits=-1;
 for(let t=0;t<1<<F.length;t++)if(bad.every(([i,a,j,b])=>((t>>i&1)!==a)||((t>>j&1)!==b))){bits=t;break;}
 return {H,L,fillers,bits,bad,area:(H-L)*313/4};
}

 const z=filler(1207,-141);
 if(z.fixed||z.area!==105481||z.bits!==189)throw Error('alternate optimum');
}
~~~

This is a lower bound only within the stated fixed-band, unit-compensation, whole-column model. It says nothing about an unrelated filler, a different base clause, or the minimum size of a Mondrian square generally.
