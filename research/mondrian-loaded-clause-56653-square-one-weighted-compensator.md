# A 56,653-tile loaded clause square with one weighted compensator

The [105,481-piece unit-compensator minimum](https://github.com/eliottcassidy2000/math/blob/ee0837587dfa9d4cedbdbed22197453dcfb0effa/research/mondrian-loaded-closure-minimal-over-unit-compensator-banks.md) changes when a compensator is itself allowed to be a two-terminal ladder. Return to the [2,985-piece loaded clause](https://github.com/eliottcassidy2000/math/blob/188d3591d3e6b78f4b901ce8bf80dcbedf1e9472/research/mondrian-equal-area-loaded-exact-one-stepped-gadget.md) with the single area-42 compensating module between heights 37 and 289. Its native width is the same \(313/4\). Take upper and lower cuts \(H=583,L=-141\). The vertical column method now gives a perfect integer square of **56,653 tiles**, with its marked exact-one clause retained.

## Nine columns and the arithmetic check

The five top columns are over the ports at heights \(76,56,50,289,43\), with widths \(111/13,39,396/13,1/6,1/12\), respectively. The four lower columns at heights \(27,26,20,0\) have widths \(1/4,36,24,18\). Their respective areas are
\[
 4329,\ 20553,\ 16236,\ 49,\ 45;\qquad 42,\ 6012,\ 3864,\ 2538.
\]
They sum to 53,668, leaving \(2,985+53,668=56,653\). Every column can be filled by the [one-strip ladder](https://github.com/eliottcassidy2000/math/blob/e042c1827806382d2351197bd6b5375f1754418f/research/mondrian-integer-perfect-square-for-every-tile-count-at-least-42.md); transpose the columns at zero-based indices \(0,2,3,4,5,6\). The horizontal stretch making the \(724\)-high box square is \(2896/313\). The same exact modular equality and reciprocal-product scan as in the [earlier filled square](https://github.com/eliottcassidy2000/math/blob/596d9d4ae44aa1fef60d7a3e004b4cb49a5180b4/research/mondrian-loaded-exact-one-closed-square-by-vertical-padding.md) verifies no within-column or cross-column shape collision, or collision with the clause. A common dilation clears the coordinates. The original [rational false-input veto](https://github.com/eliottcassidy2000/math/blob/188d3591d3e6b78f4b901ce8bf80dcbedf1e9472/research/mondrian-equal-area-loaded-exact-one-stepped-gadget.md) still applies, since the original compensator is restored with its prescribed seam loads.

## Lower bound in the enlarged filler model

Keep the native gate and band, allow arbitrary compensator drops, and allow each positive integer compensator area \(w\) to be either a single unit tile or a whole ladder with \(w\ge42\). Keep every upper/lower filler as an independent column containing at least 42 pieces. The fixed top columns force \(H\equiv11\bmod13,\ H\equiv7\bmod12\), hence \(H\equiv115\bmod156\). The lower quarter-width column forces \(L\le-141\). If the bank has any ladder compensator, its positive current \(w/d\) is at most the entire compensating current \(1/6\), so \(d\ge6w\). Its upper filler has area \(w(H-37-d)/d\), at most \((H-37)/6-w\). Requiring at least 42 and \(w\ge42\) forces \(H\ge541\), so the first possible congruent cut is 583. If there are only unit compensators, the previous subset argument forces the larger cut 1207. Thus \(H=583,L=-141\) attains the **exact** minimum in this model, not merely for the original single area-42 compensator. In fact \(H=583\) allows at most one ladder compensator: two would require total current at least \(2\cdot84/(583-37)>1/6\), from \(w/d\ge (w+42)/(H-37)\).

This is still a marked local square. It does not freely expose or share variables, and is not a universal lower bound for alternative fillers or seam designs.

## Exact collision replay
~~~js
const seeds=[[715545600,1366041600],[374809600,1366041600],[357772800,1366041600],[345893625,1366041600],[337328640,1366041600],[321995520,1366041600],[314448750,1366041600],[306662400,1366041600],[295162560,1366041600],[293485500,1366041600],[292723200,1366041600],[281746080,1366041600],[268329600,1366041600],[266805000,1366041600],[256132800,1366041600],[245968800,1366041600],[234788400,1366041600],[223608000,1366041600],[220114125,1366041600],[213444000,1366041600],[200103750,1366041600],[184476600,1366041600],[167706000,1366041600],[161417025,1366041600],[146742750,1366041600],[125779500,1366041600],[114345000,1366041600],[73371375,1366041600],[66701250,1366041600],[61492200,1366041600],[55902000,1366041600],[49193760,1366041600],[46957680,1366041600],[44721600,1366041600],[42688800,1366041600],[42166080,1366041600],[40249440,1366041600],[38332800,1366041600],[37480960,1366041600],[36590400,1366041600],[35777280,1366041600],[34073600,1366041600]];

const P=(1n<<61n)-1n,C=new Map([[1,1n]]);
function inv(a){if(C.has(a))return C.get(a);let s=1n,v=BigInt(a);
 for(let e=P-2n;e;e>>=1n){if(e&1n)s=s*v%P;v=v*v%P;}C.set(a,s);return s;}
const mul=(a,b)=>a*b%P,frac=(a,b)=>[mul(BigInt(a),inv(b)),mul(BigInt(b),inv(a))];
const mods=[[333,37],[333,19],[333,37],[333,19],[333,17],[333,39],[396,11],[396,13],[75,17],[75,19],[1,4],[1,6],[1,12],[42,252]];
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
 const rects=[[111,13,H-76],[39,1,H-56],[396,13,H-50],[1,6,H-289],[1,12,H-43],[1,4,27-L],[36,1,26-L],[24,1,20-L],[18,1,-L]];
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

const z=filler(583,-141);
if(z.fixed||z.area!==56653||z.bits!==125||
 z.fillers.reduce((a,[k])=>a+k,0)!==53668)throw Error('single-compensator closure');
~~~
