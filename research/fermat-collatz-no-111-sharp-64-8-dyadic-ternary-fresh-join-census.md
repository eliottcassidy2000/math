# Depth 64 × reverse depth 8: exact whole-class Collatz certificates

Continue the [no-111 survivor count](https://github.com/eliottcassidy2000/math/blob/4a19181a4058de04edf17577e92d1ec3fcb3340f/research/fermat-collatz-no-111-nondescending-lift-sharp-growth.md) and the [shared ternary compiler](https://github.com/eliottcassidy2000/math/blob/5434484a08de019efdd764c98a0ce23dd64d4908/research/collatz-shared-ternary-cylinder-forward-reverse-census.md). Use the shortcut Collatz map throughout. Of the 74,130 dyadic classes that avoid 111 and have no descent on any positive lift for 64 steps, **29,411** have a smaller fresh reverse branch of length at most 8 for *every* lift, allowing any landing from 0 to 64. Every one of the other **44,719** classes is covered on the **same 37 of 81 seed residues** modulo 81. Thus exactly **4,036,894 of 6,004,530** combined classes are covered, leaving **1,967,636** in the restricted test. There are no exceptional small positive lifts inside these combined classes. This is finite coverage, not Collatz.

The previous local 100 test covered 29,348 dyadic classes. Searching all possible inverse words adds only 63 whole dyadic classes, but the conditional ternary certificate covers nearly half of every remaining class. All the conditional certificates at this budget can already be placed at the seed (landing 0); early nonzero landings introduce no additional conditional residues. This does not mean later landings are redundant for the whole dyadic certificates.

## Same-seed affine comparisons

At landing t with k forward odd steps write y=(3^k x+C)/2^t. An incoming word of r steps with s odd steps has forward offset D. Its reverse candidate is
```text
z = (a x+b)/M,       a=2^r 3^k, b=2^r C−2^t D, M=2^t 3^s.
```
Fresh means that the first inverse edge differs in parity from the actual last forward edge, except at t=0 where either is available. If integers with the right forward word satisfy the divisibility, all intermediate inverse parities follow by reversing even and odd affine steps (equivalently, the reverse word's parity class is forced modulo 2^r). Positive landing values give positive integral preimages through every allowed reverse step.

When s≤k, divisibility by 3^s is constant across the forward dyadic class. Propagate all inverse words in this register: at its least representative X the landing is Y, with increment P=3^k per unit of the dyadic lift. An even inverse doubles Y,P. An odd inverse is permitted if Y≡2 mod 3 and 3 divides P, and sends them to ((2Y−1)/3,2P/3). Keep the least real threshold on the original seed x for z<x. The exact trie carries these thresholds unchanged as a prefix splits into smaller residue classes. The depth-64 whole-class counts at reverse budgets 1,2,3,4,5,6,7,8 are 29,351, 29,351, 29,351, 29,411, 29,411, 29,411, 29,411, 29,411. Thus three extra one-edge joins are not captured by the literal 100 pattern, and sixty further classes first enter at reverse budget four.

If s>k, it suffices to split the **original** x modulo 3^(s−k), keeping 2^r invertible there after division by 3^k. Such a split is possible only before the forward odd count reaches R=8. The two early prefixes through the eighth odd mark are `110110110101` and `11011011011`. An exact enumeration of signed affine words on those two early branches finds the same mask as at the root, with minimal ternary period 81. The root covers 27 of the 27 residues congruent to 2 mod 3, 10 of the residues congruent to 1, and none congruent to 0, all out of 81. For every residual dyadic class CRT therefore gives the same count 37 with no coupling to a different seed.

## No hidden finite exceptions

For every marked nondescending prefix, C≤t·3^k/3: an odd increment at step j+1 adds 2^j/3^(k_j+1) to C/3^k, and 3^k_j≥2^j. Also 0≤D≤3^r−2^r (induct on either next parity). If a>M, z<x would force x<2^t(3^r−2^r)/(a−M); taking the exact maximum of the integer floors for t≤64, r≤8 gives 633. If a<M, x>710 guarantees the smaller-root inequality whenever integrality holds, by the bound a·t/[3(M−a)]. If a=M the intercept sign alone decides. The smallest positive representative across the 74,130 dyadic classes is 27,584,393,904,123, so these conservative thresholds cover every lift. This part is essential: the count is not just asymptotic in the lift parameter.

## Exact replay

```js
function run(H,R) {
 const p=[1n],q=[1n];for(let n=1;n<=H+R;n++){p.push(p.at(-1)*3n);q.push(q.at(-1)*2n);}
 let A=[{x:0n,c:0n,k:0,r:0,M:Array(R+1).fill(null)}];
 const out=[];
 const divFloor=(a,b)=>{let x=a/b;return a<0n&&a%b?x-1n:x;};
 for(let n=1;n<=H;n++){
  const B=[];for(const {x,c,k,r,M} of A)for(let bit=0;bit<2;bit++){
   if(bit&&r===2)continue;
   const K=k+bit,Q=q[n], P=p[K];if(P<=Q)continue;
   const v=(p[k]*x+c)/q[n-1];
   const X=x+q[n-1]*((v&1n)^BigInt(bit));
   const C=bit?3n*c+q[n-1]:c;
   const Y=(P*X+C)/Q, M2=M.slice();
   function test(y,a,len){ 
    if(a>Q || (a===Q&&y>=X))return;
    // u indexes the lifted seed X+Q*u, and y+a*u is the alternate source.
    const pos=divFloor(-y,a)+1n;
    const smaller=a===Q?0n:divFloor(y-X,Q-a)+1n;
    const u=pos>smaller?(pos>0n?pos:0n):(smaller>0n?smaller:0n);
    const need=X+Q*u;
    for(let j=len;j<=R;j++)if(M2[j]===null||M2[j]>need)M2[j]=need;
   }
   function walk(y,a,len) {
    test(y,a,len);
    if(len===R||M2[len]!==null&&M2[len]<=X)return;
    // a increases under even inversion and decreases under odd inversion.
    if((a<<BigInt(R-len))>q[R-len]*p[R-len]*Q) return;
    walk(y*2n,a*2n,len+1);
    if(a%3n===0n&&y%3n===2n)walk((2n*y-1n)/3n,2n*a/3n,len+1);
   }
   if(M2[1]===null||M2[1]>X){
    if(bit)walk(2n*Y,2n*P,1);
    else if(P%3n===0n&&Y%3n===2n)walk((2n*Y-1n)/3n,2n*P/3n,1);
   }
   B.push({x:X,c:C,k:K,r:bit?r+1:0,M:M2});
  } A=B;
  if([12,27,30,40,50,64].includes(n)){
   const full=Array(R+1).fill(0), eventual=full.slice();
   for(const {x,M} of A)for(let j=1;j<=R;j++)if(M[j]!==null){eventual[j]++;if(x>=M[j])full[j]++;}
   out.push([n,A.length,full.slice(1),eventual.slice(1),A.reduce((x,y)=>x===null||y.x<x?y.x:x,null).toString()]);
  }
 }
 return out;
}
function early(R){
 const P=[1n],Q=[1n]; for(let j=1;j<=3*R;j++){P.push(P.at(-1)*3n);Q.push(Q.at(-1)*2n);}
 const masks=new Map;
 const gcdInv=(a,m)=>{let b=m,u=1n,v=0n;while(b){const q=a/b;[a,b]=[b,a%b];[u,v]=[v,u-q*v];}return (u%m+m)%m;};
 const D=Number(P[R]);
 const root=new Uint8Array(D);
 function mark(n,k,C,incoming,B) {
  function walk(a,b,s,e){
   if(s>k&&a<=Q[n]*P[s]&&(a<Q[n]*P[s]||b<0n)){
    if(b%P[k]===0n){const m=P[s-k],z=((-b/P[k])*gcdInv(a/P[k],m)%m+m)%m;
      for(let i=Number(z);i<D;i+=Number(m))B[i]=1;}
   }
   if(e===R)return;
   walk(2n*a,2n*b,s,e+1);
   walk(2n*a,2n*b-Q[n]*P[s],s+1,e+1);
  }
  if(n===0||incoming===1)walk(2n*P[k],2n*C,0,1);
  if(n===0||incoming===0)walk(2n*P[k],2n*C-Q[n],1,1);
 }
 mark(0,0,0n,-1,root);
 function scan(w,k,r,c,B){
  const n=w.length;
  if(k>=R){masks.set(w,B);return;}
  for(let t=0;t<2;t++){
   if(t&&r===2||P[k+t]<=Q[n+1])continue;
   const W=w+t,K=k+t,C=t?3n*c+Q[n]:c,next=B.slice();
   if(K<R)mark(n+1,K,C,t,next);
   scan(W,K,t?r+1:0,C,next);
  }
 }
 scan("",0,0,0n,root);
 const M=[...masks].map(([w,a])=>[w,a.reduce((x,y)=>x+y),[0,1,2].map(z=>a.reduce((x,y,j)=>x+(j%3===z?y:0),0))]);
 return {mod:D,root:root.reduce((x,y)=>x+y),M,P:[...masks].map(([w,a])=>[w,Array.from({length:R+1},(_,k)=>3**k).find(h=>a.every((x,i)=>x===a[i%h]))]), rootP:Array.from({length:R+1},(_,k)=>3**k).find(h=>root.every((x,i)=>x===root[i%h]))};
}
let upper=0n,down=0n;
const p=Array.from({length:65},(_,i)=>3n**BigInt(i)),q=Array.from({length:65},(_,i)=>2n**BigInt(i));
for(let t=0;t<=64;t++)for(let k=0;k<=t;k++)if(p[k]>=q[t])for(let r=1;r<=8;r++)for(let s=0;s<=r;s++){
  const A=q[r]*p[k],M=q[t]*p[s];
  if(A>M){const x=q[t]*(p[r]-q[r])/(A-M);if(x>upper)upper=x;}
  if(A<M){const x=A*BigInt(t)/(3n*(M-A));if(x>down)down=x;}
}
if(upper!==633n||down!==710n)throw Error("cutoffs");
const [n,total,full,ev,min]=run(64,8).at(-1), z=early(8);
if(n!==64||total!==74130||full[7]!==29411||JSON.stringify(full)!==JSON.stringify(ev)||min!=="27584393904123")throw Error("dyadic census");
if(z.root!==2997||z.rootP!==81||z.M.length!==2||z.M.some(x=>x[1]!==z.root))throw Error("ternary census");
if(total*81-(total-full[7])*(81-z.root/81)!==4036894)throw Error("joint census");
```
Direct reverse-tree checks on eight separate least dyadic representatives, lifted through all 81 ternary possibilities, yielded four full classes and four with exactly 37 covered lifts. The [proof of pre-drop first mergers](https://github.com/eliottcassidy2000/math/blob/e66656ee02d4c73865227aa789bd0a3a41f9bb2a/research/littlewood-collatz-growing-adjacent-first-merge-before-descent.md) gives a complementary unbounded construction; this census asks which arbitrary supplied addresses the short certificate bank covers. It does not extend any fixed Pell square-join exclusion.