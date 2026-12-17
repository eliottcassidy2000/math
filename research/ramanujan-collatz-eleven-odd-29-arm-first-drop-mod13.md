# The exhibited eleven-odd double-square orbit drops four steps after its join

The [sharp 29-step result](https://github.com/eliottcassidy2000/math/blob/c1be31b0525efedf46f660ece1373c334fffbbec/research/collatz-eleven-odd-terminal-square-chord-sharp-29-square-rival.md) supplies a raw square chord and a smaller square rival at the terminal sixth cooling landing after eleven odds. On its explicit progression, the first drop is **four shortcuts after the landing**, at step 21 from the original seed, and **is never square**. This is about the displayed progression, not every phase of the length-29 norm equation.

Write M=308219, A=177147, C=175099, chord q², landing y=(Aq²+C)/M and seed n=q²−y. The supplied dyadic residue gives q≡107488 mod 32768, hence y≡1 mod16. The next parity word is 1010 and the drop candidate is (9y+7)/16. The signed numerators at j=0,…,4 after the join, after multiplying the difference from n by 2^j M, are
```
  46075 q² + 350198
 269297 q² +1183714
   7153 q² +1533912
 545747 q² +5134216
−502829 q² +6535008.
```
Only the last is negative throughout the progression (indeed for q≥4). The original proof already checks all steps before the marked join.

Keep the same Pell exponent. In the norm equation with X=32768q and Y=81 times the rival's square root, exponent 25186 gives (X,Y)≡(5,7) mod13, and the progression step 14495514624 is the identity mod13. So q≡12 and the first drop is 8 mod13, a nonsquare. The odd landing itself was already nonsquare (2 mod3); that is a different marked address. This is a phase-specific result, not Collatz descent.

```js
function mm(u,v,D,m){return [(u[0]*v[0]+D*u[1]*v[1])%m,(u[0]*v[1]+u[1]*v[0])%m];}
function pm(a,j,D,m){let b=[1n,0n];for(;j;j>>=1n,a=mm(a,a,D,m))if(j&1n)b=mm(b,a,D,m);return b;}
function unit(D){const d=BigInt(Math.floor(Math.sqrt(Number(D))));let P=0n,Q=1n,b=1n,c=0n,e=0n,f=1n;for(;;){
 const a=(P+d)/Q;[b,c]=[a*b+c,b];[e,f]=[a*e+f,e];if(b*b-D*e*e===1n)return [b,e];P=a*Q-P;Q=(D-P*P)/Q;
}}

const D=616438n,U=unit(D);
const Z=[228835682118509914722013851166208701751872456710873887530250426429376647751525923866088n,
291460055416406090828129903516737416000396836155755137050399319750687613675682546419n];

const M=308219n,A=177147n,C=175099n,J=25186n,P=14495514624n;
const dy=81n*2n**30n,[xd,yd]=mm(Z,pm(U,J,D,dy),D,dy);
if(xd%65536n||yd%81n||String(pm(U,P,D,dy))!=="1,0")throw Error("dyadic address");
const qd=xd/32768n;if((A*qd*qd+C-M)%16n!==0n)throw Error("landing phase");
const [x,y]=mm(Z,pm(U,J,D,13n),D,13n);
if(x!==5n||y!==7n||String(pm(U,P,D,13n))!=="1,0")throw Error("prime phase");
const q=12n;if((32768n*q-x)%13n)throw Error("root phase");
if((16n*M*8n-9n*A*q*q-9n*C-7n*M)%13n)throw Error("drop residue");
for(let z=0n;z<13n;z++)if(z*z%13n===8n)throw Error("8 square");

```

## All four shortest-arm rays: the square-drop veto is complete

The [four-ray classification](https://github.com/eliottcassidy2000/math/blob/e08d72d675a1d1b0e9948260515a5670e20afb4a/research/collatz-eleven-odd-terminal-29-square-rival-four-pell-rays.md) gives one marked exponent modulo 442368 on each ray. On these **entire four rays**, q≡2 mod4 gives y≡5 mod8 and the forward word after the meeting is `100`: at its third step the height is (3y+1)/8, below n since the signed numerator is −517135 q²+2234308, while the previous two heights are the positive rows above. That drop is 2 mod3. For q≡0 mod4, y≡1 mod16 and the existing four-step calculation applies.

In the table order of that classification, on rays 1 and 2 the odd number of strides gives q≡0 mod4, and on rays 3 and 4 the even number does. Doubling the stride preserves the marked dyadic states mod 131072. The doubled stride is also the identity mod31. In the four q≡0 branches the first drop residues mod31 are consequently **24,27,27,24**, all nonsquares. Thus the only two first-drop times for shortest-arm seeds are step 20 and step 21 from the original seed, each in half of the exponent positions on each ray; neither drop can be square. This closes the full classified shortest-arm family, not longer rival tapes.

Replay of the shared phase (based on the four-ray paper's reduction and continued fractions):

```js
const mod=(x,m)=>(x%m+m)%m;
function isqrt(n){if(n<0n)return -1n;if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let y=(x+n/x)>>1n;if(y>=x)return x;x=y;}}
function unit(D){const a0=isqrt(D);if(a0*a0===D)return null;let m=0n,d=1n,a=a0,x0=0n,x=1n,y0=1n,y=0n;for(let k=1;k<=10000;k++){[x0,x]=[x,x*a+x0];[y0,y]=[y,y*a+y0];if(x*x-D*y*y===1n)return[x,y,k];m=d*a-m;d=(D-m*m)/d;a=(a0+m)/d;}return null;}
const C=7543928026n,D=616438n,[A,B]=unit(D),cap=A*(isqrt(C)+1n);
function inv(x,m){let a=x,b=m,u=1n,v=0n;while(b){let q=a/b;[a,b]=[b,a-q*b];[u,v]=[v,u-q*v];}if(a!==1n)throw Error('inv');return mod(u,m);}
const fs=[2n,1181n,3193873n],roots=fs.map(p=>{let a=[],N=Number(p),d=Number(D%p);for(let i=0;i<N;i++)if(i*i%N===d)a.push(BigInt(i));return a;});
const rs=[];for(const a of roots[0])for(const b of roots[1])for(const c of roots[2])rs.push(mod([a,b,c].reduce((s,r,i)=>{let m=C/fs[i];return s+r*m*inv(m%fs[i],fs[i]);},0n),C));
const floor=(x,y)=>{let q=x/y;return y*q===x||((x<0n)===(y<0n))?q:q-1n;};
function reps(r){let P=-r,Q=C,k0=0n,k1=1n,y0=1n,y1=0n,ans=[];const s=isqrt(D);
 for(let i=0;i<10000;i++){let a=floor(s+P,Q);if(Q<0n&&(s+P)%Q===0n)a--;
 [k0,k1]=[k1,a*k1+k0];[y0,y1]=[y1,a*y1+y0];if(y1>cap)return ans;
 let x=r*y1+C*k1;if(y1>0n&&x>0n&&x*x-D*y1*y1===C)ans.push([x,y1,r,i]);
 P=a*Q-P;Q=(D-P*P)/Q;
 }throw Error('CF');}
function step(x,y,m){return [mod(A*x+D*B*y,m),mod(B*x+A*y,m)];}
function clock(x,y,m,pass){let u=mod(x,m),v=mod(y,m),i=0,h=[];const p=u,q=v;do{if(pass(u,v))h.push(i);[u,v]=step(u,v,m);i++;if(i>3000000)throw Error('clock');}while(u!==p||v!==q);return [i,h];}
const gcd=(a,b)=>b?gcd(b,a%b):a;


function mm(u,v,D,m){return [(u[0]*v[0]+D*u[1]*v[1])%m,(u[0]*v[1]+u[1]*v[0])%m];}
function pm(a,j,D,m){let b=[1n,0n];for(;j;j>>=1n,a=mm(a,a,D,m))if(j&1n)b=mm(b,a,D,m);return b;}

const U=[A,B],ph=[417181n,286778n,155589n,25186n],Z=rs.flatMap(reps),dy=131072n,p=31n;
const stride=442368n, S2=pm(U,2n*stride,D,dy), S31=pm(U,2n*stride,D,p);const out=[];
if(String(S31)!=="1,0")throw Error("prime stride");
for(const [i,[x,y]] of Z.entries()){
 const a=mm([x,y],pm(U,ph[i],D,dy),D,dy);
 if(String(mm(a,S2,D,dy))!==String(a))throw Error("dyadic period");
 for(let j=0;j<2;j++){
  const exp=ph[i]+BigInt(j)*stride,q4=mm([x,y],pm(U,exp,D,dy),D,dy)[0]/32768n;
  if(q4!==0n&&q4!==2n)throw Error("root parity");
  if(q4!==0n)continue;
  const [b]=mm([x,y],pm(U,exp,D,p),D,p),q=mod(b*inv(32768n%p,p),p);
  const d0=mod((1594323n*q*q+3733424n)*inv(16n*308219n%p,p),p);
  if(Array.from({length:31},(_,k)=>BigInt(k*k)%p).includes(d0))throw Error("square drop");
  out.push([i,j,Number(q),Number(d0)]);
 }
}
if(JSON.stringify(out)!=="[[0,1,8,24],[1,1,25,27],[2,0,25,27],[3,0,8,24]]")throw Error("phases");
```
