# The unsigned seed reads the next five-adic digit at 8,191

On all four marked rays of the named twenty-odd 29-step repair, the ordinary seed modulo 8,191 already determines the next digit of the chord root c/5. No sign or named incoming parent is needed. At 65,537 even the full signed point leaves all phases of that digit possible, by the [marked order calculation](https://github.com/eliottcassidy2000/math/blob/12814ba81209aae40648a0b569d79d4db3c6051a/research/ramanujan-collatz-29-word-five-phase-visibility-two-primes.md). On the marked orientations with the chosen positive X sign, c is always 20 mod 25 and is 20, 45 or 95 mod 125. These are the three distinguished values below; simultaneously negating both coordinates negates c and therefore negates the output convention, not the phase. We keep the original orientation convention used for the marked repair.

## A degree-39 unsigned clock and two bits

At p=8191 let V=X+√K Y and V'=X−√K Y in the split field; VV'=N. Put s=4X²−2N=V²+V'². The seed determines s, because it is an affine function of X² with nonzero slope at this prime. Compute
```
L₀=2; L₁=s; L_{j+1}=sL_j−N²L_{j−1} (mod 8191);
L₃₉=V^78+V'^78.
```
The marked norm-one unit has order 195 at this prime (585 divided by gcd(585,24576)=3). Consequently L₃₉ only sees the marked index modulo five. In contrast to a signed coordinate, it is unchanged by conjugation and by overall sign. The exact dictionary, common to all four marked charts in the stated root convention, is:
```
c mod 125 = 20: L₃₉ in {2392,6411}
c mod 125 = 45: L₃₉ in {714,2263}
c mod 125 = 95: L₃₉ = 4602
```
The whole seed has 195 distinct residues across these charts. The groups have sizes 78, 78, and 39. Applying the nonzero-square bit to L₃₉+1 and L₃₉+7 gives three distinct binary words, so two compressed reports are necessary and sufficient. This is a phase read on one repair, not a square gate on arbitrary reverse sources.

Degree 39 is sharp for a nonconstant polynomial in s whose value depends only on the index mod 5. Indeed τ=V² runs through a full order-195 coset, with s=τ+N²/τ. A polynomial of degree d<39 becomes a Laurent polynomial of frequencies −d,…,d. Shifting the index by five multiplies τ by a primitive 39th root. If the difference vanishes on all 195 points of the coset it vanishes identically (after multiplying by τ^d its degree is at most 2d). Only the constant Laurent term is fixed at these frequencies. This is a polynomial-degree lower bound for a phase-constant scalar, not a lower bound on every possible logic circuit.

## Why directly shifting the seed is different

Scan the 8191 tests “is n+b a nonzero square mod 8191?”. The only tests constant on even one digit class are b=1050 and 4795, and those are zero on the entire marked board. Every nonconstant shift splits every class. Moreover, for every pair of distinct nonconstant shifts, the total number of class-pattern incidences among the four binary patterns is either 11 (1,522 pairs) or 12 (33,524,244 pairs). Thus **three raw shifted bits cannot read the digit, even with adaptive choice**. After any nonconstant first query, each of its branches still contains three labels. Any different nonconstant second query, restricted to either first-answer branch, has at least five incidences (the other branch has at most six). One further bit could separate at most four incidences across the two second-answer values. Repeating the first bit or using a constant second query leaves three labels with just one bit left. Starting with a constant query also cannot work. The lower bound is about this particular family of raw seed predicates, not arbitrary threshold or polynomial sensors.

The [corrected cooling-character chart](https://github.com/eliottcassidy2000/math/blob/900651295407af7ccaae600691ef85b5993e3151/research/collatz-cooling-characters-65537-and-8191-robust-joint-read.md) reads a different mark. It is the power-sum compression rather than the prime 8191 alone that makes the next five-adic digit cheap to observe.

```js
const D=20945872230n,N=4837154307850n,p=65537n,Q=294912n;
const mod=(a,m=p)=>(a%m+m)%m;
function mul([a,b],[c,d],m){return [mod(a*c+D*b*d,m),mod(a*d+b*c,m)];}
function pow(x,k,m){let z=[1n,0n];for(;k;k>>=1n,x=mul(x,x,m))if(k&1n)z=mul(z,x,m);return z;}
const inv=(x,m)=>pow([x,0n],m-2n,m)[0];
function floor(a,b){if(b<0n)return floor(-a,-b);return (a-mod(a,b))/b;}
function rep(z,T){
 const m=N/25n;let P=z,Q=m,U=0n,u=1n,V=1n,v=0n;
 for(let i=0;i<=T;i++){
   const a=floor(P+144726n+(Q<0n?1n:0n),Q);
   [U,u]=[u,a*u+U];[V,v]=[v,a*v+V];
   P=a*Q-P;Q=(D-P*P)/Q;
 }
 const x=5n*(m*u-z*v),y=5n*v;
 if(x*x-D*y*y!==N)throw Error("norm");
 return [x,y];
}
const R=rep(126217991262n,1395),T=rep(67268181052n,9931);
if(R.map(x=>x%Q).join()!=="211240,245109"||T.map(x=>x%Q).join()!=="172124,98073")throw Error("mark");

function cfUnit(H,D,m){
 let P=0n,Q=1n,C=[H];do{let k=C.at(-1);P=Q*k-P;Q=(D-P*P)/Q;C.push((H+P)/Q);}while(C.at(-1)!==2n*H);
 let L=C.length-1,n=L*(L%2?2:1),a=1n,b=0n,c=0n,d=1n;
 for(let i=0;i<n;i++){let k=i===0?H:C[1+(i-1)%L];[a,b]=[(k*a+b)%m,a];[c,d]=[(k*c+d)%m,c];}
 return[a,c];
}

const p1=8191n,p5=125n;
let e=cfUnit(144726n,D,p1),e5=cfUnit(144726n,D,p5);
const T5=pow(e5,24576n,p5),T1=pow(e,24576n,p1);
const inv5=s=>{let x=1n;while(mod(x*s,p5)!==1n)x++;return x;}; 
let S=[];
for(let [I,s,j] of [[0,1,494],[0,-1,24082],[1,1,24081],[1,-1,495]]){
 const Z=I?T:R;
 let a=[Z[0],BigInt(s)*Z[1]],b=mul(a,pow(e,BigInt(j),p1),p1),c=mul(a,pow(e5,BigInt(j),p5),p5);
 const B=[];
 for(let k=0;k<195;k++){
  let x=b[0],y=b[1],g=mod(c[0]*inv5(32768n),p5);
  let N=mod((1n<<20n)*(4n*mod(x*inv(32768n,p1),p1)**2n+5n)*inv(D/6n,p1)-1n,p1);
  B.push([k,Number(x),Number(y),Number(N),Number(g)]);
  b=mul(b,T1,p1);c=mul(c,T5,p5);
 }
 S.push(B);
}

const rows=new Map(),obs=new Map();const m=8191n;
for(const B of S)for(const [k,x,y,n,d] of B){
 if(rows.has(n)&&rows.get(n)!==d)throw Error("unsigned seed collision");
 rows.set(n,d);
 const z=mod(4n*BigInt(x)**2n-2n*N,m);let a=2n,b=z;
 for(let i=1;i<39;i++)[a,b]=[b,mod(z*b-N*N*a,m)];
 if(obs.has(Number(b))&&obs.get(Number(b))!==d)throw Error("trace collision");
 obs.set(Number(b),d);
}
if(rows.size!==195||JSON.stringify([...obs].sort((a,b)=>a[0]-b[0]))!=="[[714,45],[2263,45],[2392,20],[4602,95],[6411,20]]")throw Error("clock");
const pChar=8191,chi=new Int8Array(pChar);for(let i=1;i<pChar;i++)chi[i*i%pChar]=1;
const K=new Map();
for(const [x,d] of obs){let k=""+chi[(x+1)%pChar]+chi[(x+7)%pChar];if(K.has(k)&&K.get(k)!==d)throw Error("compressed reads");K.set(k,d);}
const G=[20,45,95].map(d=>[...rows].filter(a=>a[1]===d).map(a=>a[0]));
if(G.map(x=>x.length).join()!=="78,78,39")throw Error("class counts");
const F=G.map(A=>(1n<<BigInt(A.length))-1n);
let C=[],constant=[];
for(let h=0;h<pChar;h++){
 let a=G.map(A=>A.reduce((z,n,j)=>chi[(n+h)%pChar]?z|(1n<<BigInt(j)):z,0n));
 let k=a.map((x,j)=>x===0n?0:x===F[j]?1:2);
 if(k.some(x=>x<2)){if(k.join()!=="0,0,0")throw Error("mixed split");constant.push(h);}else C.push(a);
}
if(constant.join()!=="1050,4795")throw Error("constant readings");
function inc(A,B,F){return Number(!!(A&B))+Number(!!(A&(F^B)))+Number(!!((F^A)&B))+Number(!!((F^A)&(F^B)));}
let k11=0,k12=0;
for(let j=0;j<C.length;j++)for(let i=0;i<j;i++){
 let k=inc(C[i][0],C[j][0],F[0])+inc(C[i][1],C[j][1],F[1])+inc(C[i][2],C[j][2],F[2]);
 if(k===11)k11++;else if(k===12)k12++;else throw Error("pair patterns");
}
if(k11!==1522||k12!==33524244)throw Error("census");
console.log([...obs], [...K],constant,k11,k12);
```
