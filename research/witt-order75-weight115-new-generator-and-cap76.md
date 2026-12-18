# An extra order-75 generator appears at weight 115

For p=5, e=2, and three equal raw order-75 tests at depth three, the [weight-114 basis](https://github.com/eliottcassidy2000/math/blob/f96f5ab55736d5b94110121fb5b7a06d364b5a29/research/weil-witt-order75-first-basis-and-sharp-slot-cap.md) has two elements. At the **next** weight 115 the dimension is **five** with no slot bounds. Equal original slot cap 75 gives zero, cap 76 gives one, and cap 77 gives all five. The cap-76 direction is a new generator, not a linear multiple of a weight-114 survivor.

## A compact new direction

Write u=x−y for the collapsing head and A,B for the original first tails. In F₅ the degree-115 common survivor at equal slot cap 76 is
```
F = x^35 y^35 u^35 [2 y^5 A − 2 x^5 B + x^4 y^4 u(x+y)].
```
The opposed normal forms certify this immediately: the A-term gives order ≥75 in X and ≥80 in Y, the B-term does the reverse, and the head term is above both thresholds. For the true shear put x=y+u and A=U₁+B−C₅(u,y), where C₅ is the usual divided binomial carry. Inside the brackets the U₁ coefficient is 2y^5 and the B coefficient is −2u^5. After the outside u^35, their needed u-powers are 35 and 38 respectively, so both pass. The remaining head coefficient is
```
x^4 y^4 u(x+y) − 2 y^5 C₅(u,y).
```
Its terms of u-degree one and two cancel: both expressions reduce to 2u y^9+4u²y^8 mod u³. The head likewise passes. The original weighted degree in either slot is at most 76 by expansion, and the head reaches that cap.

To see why F is new, examine the A-coefficient of the named weight-114 non-head direction in the linked proof: after removing x^35 y^35 u^35 it is y³(x+2y). No linear multiple of that coefficient can become 2y^5, and the weight-114 head direction has no A-coefficient. Multiplying both weight-114 directions independently by x and y supplies four independent directions: independence first follows on their A-coefficients, then on the head terms. Together with F this gives five explicit independent survivors.

## Exact rank and sharp fixed-weight caps

The replay independently forms all opposed-sector basis columns (it includes the higher Witt digit), substitutes the integer-ghost polynomial for X=U+_W Y, then discards the monomials of raw order ≥75 in the shear normal form. The remaining coefficient vectors are the failed-read matrix. Columns are ordered by max(original slot weights), so the same rank calculation verifies the sharp caps. The unbounded column counts and ranks are 2590/2590 at 113, 2806/2804 at 114, and 3048/3043 at 115. At weight 115, cap 76 keeps 3002 columns of rank 3001. This does not settle minimum cap over every later weight.

Implementation details: digits of the integer address pack exponents in base 128, which does not wrap at these total weights; 2nd-tail substitution is computed by exact BigInt division before reduction mod 5. Opposed columns use the named normal forms R_X=x^25 X₂+A^10 and R_Y=y^25 Y₂+B^10. Third-chart reduction uses U₁^10=R_U−u^25 U₂. Gaussian elimination is over F₅.

```js
const p=5,P=[1,128,16384,2097152,268435456,34359738368,4398046511104], mod=x=>(x%5+5)%5;
function mons(i,a=1){return new Map([[i,a]]);}
function add(Z,B,c=1,integ=false){for(const [i,x] of B){const y=integ?(Z.get(i)??0n)+c*x:mod((Z.get(i)??0)+c*x);if(y)Z.set(i,y);else Z.delete(i);}return Z;}
function mul(A,B,integ=false){const C=new Map();for(const [i,x] of A)for(const [j,y] of B){const k=i+j,u=integ?(C.get(k)??0n)+x*y:mod((C.get(k)??0)+x*y);if(u)C.set(k,u);else C.delete(k);}return C;}
function exp(A,n,integ=false){let z=mons(0,integ?1n:1);for(let i=0;i<n;i++)z=mul(z,A,integ);return z;}
const C0=new Map([[P[0],1n],[P[3],1n]]),C1=new Map([[P[1],1n],[P[4],1n]]);
const w=add(new Map([[5*P[0],1n],[5*P[3],1n]]),exp(C0,5,true),-1n,true);
const b=add(new Map(C1),new Map([...w].map(([j,k])=>[j,k/5n])),1n,true);
const z=add(new Map([[25*P[0],1n],[25*P[3],1n],[5*P[1],5n],[5*P[4],5n]]),exp(C0,25,true),-1n,true);
add(z,exp(b,5,true),-5n,true);
if([...z.values()].some(x=>x%25n)) throw Error("nonintegral");
const c2=add(new Map([[P[2],1],[P[5],1]]),new Map([...z].map(([k,v])=>[k,Number(v/25n%5n)])));
const drop=m=>new Map([...m].map(([k,v])=>[k,mod(Number(v))]).filter(([,v])=>v));
const c0=drop(C0),c1=drop(b),RR=add(mul(exp(c0,25),c2),exp(c1,10));
const RY=new Map([[25*P[3]+P[5],1],[10*P[4],1]]);
const powcache=new Map();
function pw(a,g,n){const x=a+":"+n;if(!powcache.has(x))powcache.set(x,n===0?mons(0):mul(pw(a,g,n-1),g));return powcache.get(x);}
const bin=(n,k)=>{let x=1n;for(let j=1;j<=k;j++)x=x*BigInt(n+1-j)/BigInt(j);return Number(x%5n);};
const unpack=k=>P.slice(0,6).map(n=>Math.floor(k/n)%128);
function forbidden(B,G){
 const Z=new Map();
 for(const [k,t] of B){
  const [a,b,d,v,w,u]=unpack(k),f=Math.floor(b/10),base=k-10*f*P[1];
  for(let j=0;j<=f;j++){
   const val=2*(a+25*(f-j))+5*(b-10*f)+75*j;
   if(val>=G)continue;
   const z=(base+(25*P[0]+P[2])*(f-j)+P[6]*j);
   const v=mod((Z.get(z)??0)+t*bin(f,j)*((f-j)%2?-1:1));
   if(v)Z.set(z,v);else Z.delete(z);
  }
 }
 return Z;
}
function slot(D,G){
 const S=[];
 for(let f=0;f*50<=D;f++)for(let d=0;50*f+25*d<=D;d++)
 for(let b=0;b<10&&50*f+25*d+5*b<=D;b++){
  const a=D-50*f-25*d-5*b;if(2*a+5*b+75*f>=G)S.push([a,b,d,f]);
 }return S;
}
function calculate(N,G=75) {
 const cols=[],pb=new Map;
 for(let i=0;i<=N;i++){
 const X=slot(i,G),Y=slot(N-i,G);
 for(const [a,b,c,f] of X)for(const [y,m,n,g] of Y){
   const poly=mul(mul(mul(pw("x",c0,a),pw("b",c1,b)),mul(pw("c",c2,c),pw("r",RR,f))),mul(mons(y*P[3]+m*P[4]+n*P[5]),pw("ry",RY,g)));
   cols.push({i,cap:Math.max(i,N-i),poly:forbidden(poly,G)});
 }}
 cols.sort((a,b)=>a.cap-b.cap);
 let count=0,rank=0,stats=[];
 for(const {i,cap,poly:Z} of cols){
  count++;
  while(Z.size){
   let k=Infinity;for(const j of Z.keys())if(j<k)k=j;
   const x=Z.get(k);if(pb.has(k)){add(Z,pb.get(k),-x);continue;}
   const inv=[0,1,3,2,4][x];for(const [j,a] of Z)Z.set(j,a*inv%5);
   pb.set(k,Z);rank++;break;
  }
  if(stats.at(-1)?.[0]===cap)stats.pop();
  stats.push([cap,count,rank,count-rank]);
 }
 return {N,columns:cols.length,rank,dim:cols.length-rank,stats};
}
const a=[113,114,115].map(n=>calculate(n));
if(a.map(z=>[z.columns,z.rank].join(":")).join()!=="2590:2590,2806:2804,3048:3043")throw Error("rank");
for(const [n,c,w] of [[114,75,0],[114,76,2],[115,75,0],[115,76,1],[115,77,5]]){
 const q=a.find(z=>z.N===n).stats.filter(s=>s[0]<=c).at(-1)?.[3]??0;
 if(q!==w)throw Error([n,c,q,w]);
}
console.log(a);
```

This is one local source-test slice, not the full auxiliary polynomial or an absolute comparison.
