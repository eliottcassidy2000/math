# Eight complete unit-clock classes for the exponent-38 Collatz word

The independently constructed [integer witnesses](https://github.com/eliottcassidy2000/math/blob/2a67a1bb9858ca6302462aafd1851deb13680dc0/research/collatz-square-mark-exponent-38-genuine-pell-realization.md) and [Littlewood's proof](https://github.com/eliottcassidy2000/math/blob/22712cc284b74121afdaff15f3ae61e563a4b21e/research/littlewood-collatz-exponent-38-integer-pell-witness.md) settle existence of isolated square-mark pairs on (2,1,2,3,38). Here is the **full positive integral family**, not only one lift. There are four positive norm seeds, each with exactly two allowed unit-clock phases mod 7·2^20:
```
root r mod N       first CF hit    allowed exponents mod 7340032
124844911430       285206           2406781, 6601085
 51669010734       209704           3806675, 6952403
153398634133       142464            387628, 3533356
 80222733437        66970            738946, 4933250
```
For root r and hit i, the seed is (r q_(i−1)+N p_(i−1))+q_(i−1)√d using the convergents of (√d−r)/N, with d=39268272421 and N=205067644867. The unit is the ratio of the next positive hit to the first. Take the indicated nonnegative unit exponents and retain starts with j≥0 in the old labelled cylinder. Every resulting pair starts at a multiple of 3, so these are exactly complementary to the [integral cycle veto](https://github.com/eliottcassidy2000/abstract-structures/blob/81aafeb8a0fa6ea8d661f7e38fea59fb02e10286/abstract-concepts/collatz-first-local-survivor-pell-cycle-veto.md).

## Why the family is complete

Any positive square-mark pair gives an integral norm point X²−dY²=N with X,Y>0. The congruences on the roots imply 2^22|X and 3|Y; the latter is automatic from the norm mod 3. Explicitly the first mark is divisible by 4, the second by 9, and the second cannot be a square with j odd (mod 4), so both roots are even and the second is a multiple of six. Reconstructing the first root and its offset asks exactly Y²≡1 mod7 in addition to these conditions; the norm already handles the full 43-bit dyadic square read. See the prior proof for that reconstruction.

Since N is squarefree, gcd(X,Y)=1 and Y is invertible mod N. Thus r=XY^(-1) mod N is one of the four displayed roots. With p=(X−rY)/N, the distance from p/Y to (√d−r)/N is 1/[Y(X+√d Y)]<1/(2Y²). The fraction is reduced, so by the continued-fraction criterion it is a convergent. Its norm N requires |Q_(n+1)|=1 with the positive sign. The exact continued-fraction scans below find only Q=1, even i=n+1, once per period of length 352160. No transients hit. At each such position the full next quotient is S+√d, S=198162. The unit ratio between consecutive hits is integral because both points have the same root r mod N and norm N. It is fixed from hit to hit: if Z_n=X_n+Y_n√d, the conjugate continued-fraction relation gives Z_(n−1)/Z_n=−conjugate(alpha_(n+1)); the intervening complete quotients repeat, so the product of these factors repeats as well.

Finally the unit has exact order 2^20 mod 2^22 and order 14 mod 7. Lifting its exponent digitwise gives one permitted class mod 2^20 per seed for X≡0 mod 2^22. Combine each with the four classes mod 14 for Y²≡1 mod7. Precisely two survive per seed. Modulo 9 the unit is (1,0) and all seed Y residues are 3 or 6. Therefore the first square root (2Y/3) is not a multiple of 3; (7x+1)/4 equals its square and forces starting x≡0 mod3, preventing a predecessor. No separate height estimate is being assumed.

## Exact replay

```js
const d=39268272421n,N=79n*2595792973n,s=198162n;
function mod(a,p){return (a%p+p)%p}
function pow(a,e,p){let x=1n;for(a=mod(a,p);e;e>>=1n,a=a*a%p)if(e&1n)x=x*a%p;return x}
function sqrta(a,p){if(pow(a,(p-1n)/2n,p)!==1n)throw Error("nonsquare");let q=p-1n,m=0;while(q%2n===0n){q/=2n;m++;}let z=2n;while(pow(z,(p-1n)/2n,p)===1n)z++;let c=pow(z,q,p),t=pow(a,q,p),x=pow(a,(q+1n)/2n,p);while(t!==1n){let k=0,u=t;while(u!==1n){u=u*u%p;k++}let b=pow(c,1n<<BigInt(m-k-1),p);x=x*b%p;t=t*b*b%p;c=b*b%p;m=k;}return x}
const p=79n,q=2595792973n,a=sqrta(d,p),b=sqrta(d,q);
const roots=[a,p-a].flatMap(a=>[b,q-b].map(b=>a+p*mod((b-a)*pow(p,q-2n,q),q)));
function isqrt(n){let x=n,y=(x+1n)/2n;while(y<x){x=y;y=(x+n/x)/2n}return x}
const S=isqrt(d), floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b);
function run(r){let P=-r,Q=N,i=0,visited=new Map(),hits=[];for(;;){let key=[P,Q,i%2].join();if(visited.has(key))return [String(r),i,visited.get(key),hits];visited.set(key,i);
 if(Q===1n||Q===-1n)hits.push([i,String(P),String(Q),i%2]);
 let a=Q>0n?floor(S+P,Q):floor(-S-1n-P,-Q);P=a*Q-P;Q=(d-P*P)/Q;i++;
 if(Q===0n||i>2e6)throw Error([i,P,Q]);
}}

function pairs(r,hit,T,modu){let P=-r,Q=N,j=0,p0=0n,p1=1n,q0=1n,q1=0n,ans=[];
 for(;j<=hit+T;j++){
  if(j===hit||j===hit+T)ans.push([mod(r*q1+N*p1,modu),q1]);
  let a=Q>0n?floor(S+P,Q):floor(-S-1n-P,-Q);
  P=a*Q-P;Q=(d-P*P)/Q;
  [p0,p1]=[p1,mod(a*p1+p0,modu)];[q0,q1]=[q1,mod(a*q1+q0,modu)];
 }return ans}
function mul([a,b],[c,e],m){return [mod(a*c+d*b*e,m),mod(a*e+b*c,m)]}
const hits=[285206,209704,142464,66970], T=352160, M=2n**25n*63n;
const ps=roots.map((r,i)=>pairs(r,hits[i],T,M));
function inv(a,m){let b=m,x=1n,y=0n;while(b){let d=a/b;[a,b]=[b,a%b];[x,y]=[y,x-d*y]}if(a!==1n)throw 0;return mod(x,m);}
const units=ps.map(([z,w])=>mul([inv(N,M),0n],mul(w,[z[0],-z[1]],M),M));

function power(a,n,m){let y=[1n,0n];while(n){if(n&1)y=mul(y,a,m);a=mul(a,a,m);n>>=1}return y;}
const wants=["124844911430:352169:9:285206,198162,1,0","51669010734:352167:7:209704,198162,1,0","153398634133:352165:5:142464,198162,1,0","80222733437:352170:10:66970,198162,1,0"];
if(roots.map(run).some((z,i)=>z.join(":")!==wants[i]))throw Error("orbit census");
const classes=[];
for(let i=0;i<4;i++){
 const start=ps[i][0], U=units[i], R=2n**22n;
 if(String(power(U,2**20,R))!=="1,0"||String(power(U,2**19,R))==="1,0"||
    String(power(U,14,7n))!=="1,0"||[2,7].some(k=>String(power(U,k,7n))==="1,0")||
    U[0]%9n!==1n||U[1]%9n!==0n||![3n,6n].includes(start[1]%9n))throw Error("unit order");
 let rs=[0],o=1;
 for(let e=1;e<=22;e++){
  const m=2n**BigInt(e);
  if(String(power(U,o,m))!=="1,0"){rs=rs.flatMap(a=>[a,a+o]);o*=2;}
  rs=rs.filter(k=>mul(start,power(U,k,m),m)[0]===0n);
 }
 if(o!==2**20||rs.length!==1)throw Error("dyadic");
 const good=Array.from({length:7},(_,j)=>rs[0]+j*o).filter(k=>mul(start,power(U,k%14,7n),7n)[1]**2n%7n===1n);
 classes.push(good);
}
if(classes.map(a=>a.join(",")).join(";")!=="2406781,6601085;3806675,6952403;387628,3533356;738946,4933250")throw Error("marked classes");
```
