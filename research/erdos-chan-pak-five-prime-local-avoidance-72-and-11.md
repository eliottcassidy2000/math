# Sharp local nonzero windows at five primes: 72 slots, or 11 at the squares

**FINITE-EXACT**, for the actual II, IP, PP recurrence clocks **after dividing the Hamilton counts by 49**. The normalization matters at 7. This extends the [three-prime window](erdos-chan-pak-sharp-31-37-67-joint-avoidance-windows.md) by adding 5 and 7. It does not assert that a phase passing these tests is prime.

A phase is good when all three normalized clocks are nonzero at each of 5, 7, 31, 37 and 67, at the indicated precision. At first precision the sharp window is **72 consecutive slots**. There are 81,835,104 good phases and exactly one run of 71 bad phases per 538,989,808-phase common period. The run starts at r=180,031,800 in the index r=s−2.

At the five prime squares the sharp length drops to **11**. There are exactly four starts of ten bad phases on a common period of 99,713,114,480; one starts at r=86,297,106,832. Any higher simultaneous exponents retain the eleven-slot upper bound, without a higher-precision sharpness claim.

## Exhaustive replay

The individual zero-mask periods are 331,469,1519,31,16, in the order 31,37,67,5,7; the corresponding square periods are 10261,17353,101773,155,112. The first- and second-precision replay checks a common scalar return of all three states at each local period. Nonzero scalar multiples preserve zero masks. In particular the 7-period does not require the scalar to be the identity.

At first precision scan only the six candidate residues modulo 16 permitted by the 7-screen, including the wraparound gap. Checking the four other residue lists gives the complete good-start set and its maximum cyclic gap. At second precision avoid scanning the much longer common period. Keep the start at 67² fixed. Every gcd between two other periods divides that center's period; conditioning on the center therefore resolves all those compatibilities. Partition each leaf by the gcd with the center, count its window masks in that bucket, and combine multiplicities whenever their OR with the center mask is all ones. The CRT produces exactly one global start for each such tuple. The calculation keeps which slots are bad, rather than treating the five clocks' periods as independent.

Node replay (the first-precision scan is the longer part):

```js
const seed=[[81281,95481,190337],[82467,97335,193995],[83673,99225,197721]];
const gcd=(a,b)=>b?gcd(b,a%b):a;
function screen(p,m){
 const q=p*p,V=seed.map(row=>row.map(x=>x%q)), saved=JSON.stringify(V);
 const A=[[],[],[],[]],B=[[],[],[],[]];
 for(let i=0;i<m*p;i++){
  let a=false,b=false;
  for(let j=0;j<3;j++){
   if(i<m&&V[j][0]%p===0){A[j].push(i);a=true;}
   if(!V[j][0]){B[j].push(i);b=true;}
   const [x,y,z]=V[j];V[j]=[y,z,(x+y+z)%q];
  }
  if(i+1===m){
   const old=JSON.parse(saved);
   if(!Array.from({length:p-1},(_,i)=>i+1).some(u=>old.every((w,j)=>w.every((v,k)=>v*u%p===V[j][k]%p))))throw Error("first period");
  }
  if(a)A[3].push(i);if(b)B[3].push(i);
 }
 {const old=JSON.parse(saved);if(!Array.from({length:q},(_,i)=>i).some(u=>u%p&&old.every((w,j)=>w.every((v,k)=>v*u%q===V[j][k]))))throw Error("period");}
 return [{T:m,lists:A},{T:m*p,lists:B}];
}
const S=[screen(31,331),screen(37,469),screen(67,1519)];
function leafCheck(A,L){
 const m=A.T,Z=new Uint8Array(m);for(let j of A.lists[3])Z[j]=1;
 return Array.from({length:m},(_,i)=>{let r=0;for(let j=0;j<L;j++)r|=Z[(i+j)%m]<<j;return r;});
}
function five(L,A,B,C,D,E){
 const T=[A,B,D,E],g=T.map(x=>gcd(x.T,C.T));
 for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)if(C.T%gcd(T[i].T,T[j].T))throw Error("unresolved");
 const M=T.map((x,i)=>{
  const V=Array.from({length:g[i]},()=>new Map());
  leafCheck(x,L).forEach((r,j)=>{const R=V[j%g[i]],s=R.get(r);if(s)s[0]++;else R.set(r,[1,j]);});
  return V;
 });
 function fused(i,j){
  const Q=new Map();
  return (x,y)=>{
   const k=x+g[i]*y;if(Q.has(k))return Q.get(k);
   const V=new Map(); for(const [a,[na,ta]] of M[i][x])for(const [b,[nb,tb]] of M[j][y]){
    const s=V.get(a|b);if(s)s[0]+=na*nb;else V.set(a|b,[na*nb,ta,tb]);
   }
   Q.set(k,V);return V;
  };
 }
 const X=fused(0,2),Y=fused(1,3),Z=leafCheck(C,L),memo=new Map(),F=(1<<L)-1;
 let n=0,w=null;
 for(let t=0;t<C.T;t++){
  const r=g.map(d=>t%d),k=r.join(",")+":"+Z[t];
  let q=memo.get(k);
  if(!q){q=[0,null];for(const [x,[nx,a,d]] of X(r[0],r[2]))for(const [y,[ny,b,e]] of Y(r[1],r[3]))if((x|y|Z[t])===F){q[0]+=nx*ny;q[1]??=[a,b,d,e];}
  memo.set(k,q);}
  n+=q[0];if(q[1]&&!w)w=[...q[1],t];
 }
 return [n,w];
}
const D=screen(5,31),E=screen(7,16);
const T=S.map(x=>x[1]);
if(five(11,...T,D[1],E[1])[0]!==0||five(10,...T,D[1],E[1])[0]!==4)throw Error("square frontier");
for(let j=0;j<10;j++)if(![...T,D[1],E[1]].some(U=>U.lists[3].includes((86297106832+j)%U.T)))throw Error("square witness");
function firstExact(A,B,C,D,E){
 const V=[A,B,C,D,E],p=[...V].map(U=>U.T);
 const bad=V.map(({T,lists})=>{const H=new Uint8Array(T);for(const x of lists[3])H[x]=1;return H;});
 const J=bad[4].flatMap?bad[4].flatMap((x,i)=>x?[]:[i]):Array.from(bad[4]).flatMap((x,i)=>x?[]:[i]);
 const P=p.reduce((a,b)=>a/gcd(a,b)*b,1);
 let first=-1,last=-1,max=0,occ=0,start=-1,good=0;
 function gap(d,s){if(d>max){max=d;occ=1;start=s;}else if(d===max)occ++;}
 for(let s=0;s<P;s+=16)for(const r of J){
  const x=s+r;
  if(bad[3][x%31]||bad[2][x%1519]||bad[1][x%469]||bad[0][x%331])continue;
  if(first<0)first=x;else gap(x-last,last+1);
  last=x;good++;
 }
 gap(first+P-last,(last+1)%P);
 return {P,first,last,max,occ,start,good,J};
}

const r=firstExact(...S.map(U=>U[0]),D[0],E[0]);
if(String([r.P,r.max,r.occ,r.start,r.good])!=="538989808,72,1,180031800,81835104")throw Error("first-precision frontier");

```
