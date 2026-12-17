# No third square at the first depth-64 chord through 32 inverse shortcuts

The [sharp 29-step square-rival repair](https://github.com/eliottcassidy2000/math/blob/80d6358e21a90849dbb5fa4b370f1c5d8c789954/research/collatz-step-five-sharp-29-double-square-every-dyadic-class.md) keeps the square chord n+y and a smaller square rival z at forward landing five. [Its shortest Pell phases](https://github.com/eliottcassidy2000/math/blob/7faa85abfa39085b0d4e4ddd5df463faf7bf04aa/research/collatz-step-five-29-square-rival-four-rays-and-extra-mark-veto.md) fail the extra square n+z. **No fresh smaller square rival of inverse length at most 32 at that landing can also have n+z square.** This covers the prescribed depth-64 dyadic survivor classes, not merely the lift realizing the shortest arm.

An even square rival makes n+z equal 3 or 7 mod 8 (since n≡3), so the third-square search may require an odd rival. Its forward initial word must be 101, hence the reverse word ends that way. The fresh first reverse step is even. The four other candidate sums and differences already fail mod 8 for any eligible odd square rival.

At the marked landing n=(32q²−85)/113 and y=(81q²+85)/113. In particular q²≡98 mod 113 and q²≡1 mod 16 on the shared prefix n≡507 mod 512. For a reverse tape of length l with h odd inverses the source has the form z=(81·2^l q²+c)/(113·3^h). The offset starts at 85 and is updated by c→2c or c→2c−113·3^h. Once a branch has a forbidden ternary denominator, later inversions cannot remove it. If choosing all odd moves in the remaining budget cannot contract the affine slope, the branch can be discarded: over l≤32 the standard all-odd upper bound on the inverse additive contribution permits an expanding word to be smaller only for n≤4,505,454, far below the least depth-64 seed. The only equal-slope word is 01111 and ends at n+20/81, not integral.

Test the three squares on the same q²,w²,v², where z=w² and n+z=v². The first equation is the reduced A q²−B w²=C; the second is 113v²=32q²−85+113w². The counts of tapes passing the joint residue bank at lengths 29,30,31,32 are 1,9,8,1. The known marked mod-17 veto closes length 29. At the longer lengths eleven candidate norms have odd valuation at an inert prime. For seven remaining norms, reduce by the stated norm-one unit ε=u+v√D into [√(N/ε),√(Nε)), where Y²≤N(u−1)/(2D); scan the finite range exactly. Then impose the 2-adic and ternary marks at the same exponent.

The four length-30 norms and the length-32 norm have no synchronized phase. At length 31 offsets 22086881909 and 23023801973 survive the two integrality clocks, on eight and two marked rays respectively. The shared stride is the identity mod 97 on the first group and mod 5 on the second group; in each case the extra n+z is frozen at a nonsquare. Thus a joint mark fails even though those two words admit the earlier two square marks. Nothing here excludes longer words or proves descent.

## Exact replay

```js
function probe(H){
 const P=Array.from({length:H+5},(_,i)=>3n**BigInt(i)),Q=P.map((_,i)=>2n**BigInt(i));

 const ps=[16,32,64,9,27,81,5,25,7,49,11,121,13,169,17,289,19,23,29,31,37,43,61,73,97,113,127,131,151,181,199,223,251,271,449,449*449];
 const mod=(x,p)=>(x%p+p)%p;
 const gd=(a,b)=>b?gd(b,a%b):a<0n?-a:a;
 const tabs=ps.map(m=>{
  const sq=Array.from(new Set(Array.from({length:m},(_,i)=>i*i%m)));
  const t=new Uint8Array(m);for(const z of sq)t[(113*z)%m]=1;
  const qs=sq.filter(x=>(m%16!==0||x%16===1)&&(m%113!==0||x%113===98));
  const Z=sq.filter(x=>m%8!==0||x%8===1);
  return {m,sq,t,qs,Z};
 });
 const veto=(A,B,C)=>{const g=gd(A,gd(B,C));A/=g;B/=g;C/=g;
 for(const {m,t,qs,Z} of tabs){
  const M=BigInt(m),a=Number(mod(A,M)),b=Number(mod(B,M)),c=Number(mod(C,M));
  const S=new Map();for(const x of qs){const z=a*x%m;if(S.has(z))S.get(z).push(x);else S.set(z,[x]);}
  if(!Z.some(z=>(S.get((b*z+c)%m)??[]).some(x=>t[mod(32*x-85+113*z,m)])))return m;
 }return {A:A.toString(),B:B.toString(),C:C.toString()};};
 const counts=[];for(let K=29;K<=H;K++){
 let nodes=0,norm=0,audit={},survivors=[];
 const tail="101";
 function visit(n,s,C,w){
  nodes++;
  if(Q[K]*81n>32n*P[s+K-n])return;
  if(C%P[Math.min(4,s)])return;
  if(s>4){
   let b=-C/P[4],j=0;while(j<s-4&&b%3n===0n){b/=3n;j++;}
   if(j<s-4&&(j%2||((b*Q[n]%3n+3n)%3n)!==1n))return;
  }
  if(n===K){const D=113n*P[s];if(((C*D%8n+8n)%8n)!==1n)return;
   norm++;const v=veto(Q[n]*81n,D,-C);
   if(typeof v==="number")audit[v]=(audit[v]??0)+1;else survivors.push({w,n,s,...v});
   return;
  }
  const e=n===0?"0":n>=K-3?tail[n-(K-3)]:"01";
  for(const b of e){if(b==="0")visit(n+1,s,2n*C,w+b);else visit(n+1,s+1,2n*C-113n*P[s],w+b);}
 }
 visit(0,0,85n,"");counts.push({K,nodes,norm,audit,survivors});
 } return counts;
}

const P=probe(32);
if(P.map(r=>r.survivors.length).join()!=="1,9,8,1")throw Error("joint local census");
const inert=new Map([["6989874727","29"],["7112066599","997"],["7153722919","59"],["7191213607","29"],["7932826279","491"],["22364590709","1889"],["22489559669","127"],["23403395189","14087"],["26107996853","191"],["28029687509","19"],["70907410271","131"]]);
function pow(a,e,p){let b=1n;for(a%=p;e;e>>=1n){if(e&1n)b=b*a%p;a=a*a%p;}return b;}
function prime(p){for(let d=2n;d*d<=p;d++)if(p%d===0n)return false;return p>=2n;}
function isqrt(n){if(!n)return 0n;let a=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){const b=(a+n/a)>>1n;if(b>=a)return a;a=b;}}
const f=(x,m)=>(x%m+m)%m,gcd=(a,b)=>b?gcd(b,a%b):a;
function inv(x,m){let a=x,b=m,c=1n,d=0n;while(b){let k=a/b;[a,b]=[b,a%b];[c,d]=[d,c-k*d];}return f(c,m);}
function mul(D,[x,y],[u,v],m){return [f(x*u+D*y*v,m),f(x*v+y*u,m)];}
function up(D,E,e,m){let x=[1n,0n];while(e){if(e&1n)x=mul(D,x,E,m);E=mul(D,E,E,m);e>>=1n;}return x;}
function clock(D,E,R,m,fn){let v=R.map(x=>f(x,m)),s=v,j=0,hit=[];do{
 if(fn(...v))hit.push(j);v=mul(D,v,E,m);j++;
}while(v[0]!==s[0]||v[1]!==s[1]);return [j,hit];}
const counts=[];
for(const {n,s,C} of P.slice(1).flatMap(x=>x.survivors)){
 const D=113n*BigInt(n%2?2:1)*BigInt(s%2?3:1),N=BigInt(C)*BigInt(n%2?2:1);
 if(inert.has(C)){const p=BigInt(inert.get(C));if(!prime(p)||N%p||N%(p*p)===0n||pow(D,(p-1n)/2n,p)!==p-1n)throw Error("inert");continue;}
 const E=D===113n?[1204353n,113296n]:[677n,26n];
 if(E[0]**2n-D*E[1]**2n!==1n)throw Error("unit");
 const L=isqrt(N*(E[0]-1n)/(2n*D)), MS=[64,3,5,7,11,13,17,19,23];
 const F=MS.map(m=>{const b=BigInt(m),S=new Set(Array.from({length:m},(_,x)=>x*x%m));return Array.from({length:m},(_,y)=>S.has(Number((N+D*BigInt(y*y))%b)));});
 const Rr=[];
 search:for(let y=0;y<=Number(L);y++){for(let j=0;j<MS.length;j++)if(!F[j][y%MS[j]])continue search;const Y=BigInt(y),T=N+D*Y*Y,X=isqrt(T);if(X*X===T)Rr.push([X,Y]);}
 const U2=1n<<BigInt(Math.ceil(n/2)),U3=3n**BigInt(Math.floor((s-4)/2));let phases=0;
 for(const [x,u] of Rr)for(const w of (u?[u,-u]:[u])){
  const R=[x,w];
  const [a,J]=clock(D,E,R,2n*U2,(x,y)=>x===U2&&y%2n===1n);
  const [b,H]=clock(D,E,R,U3,(_,y)=>y===0n);
  const g=gcd(a,b);for(const i of J)for(const j of H){if((j-i)%g)continue;phases++;
    const T=BigInt(a)*BigInt(b/g),ph=BigInt(i)+BigInt(a)*f(BigInt((j-i)/g)*inv(BigInt(a/g),BigInt(b/g)),BigInt(b/g));
    const p=C==="22086881909"?97n:5n;
    if(up(D,E,T,p).join()!=="1,0")throw Error("stride");
    const [V,W]=mul(D,R,up(D,E,ph,p),p),q=f(V*inv(U2,p),p),z=f(W*inv(U3,p),p)**2n;
    const total=f((32n*q*q-85n)*inv(113n,p)+z,p);
    if(pow(total,(p-1n)/2n,p)!==p-1n)throw Error("third mark");
  }
 }
 counts.push([n,C,Rr.length,phases]);
}
if(JSON.stringify(counts)!=='[[30,"7100958247",1,0],[30,"7331803687",4,0],[30,"7458334759",1,0],[30,"8359868647",16,0],[31,"22086881909",4,8],[31,"23023801973",1,2],[32,"69150553951",2,0]]')throw Error(JSON.stringify(counts));

```
