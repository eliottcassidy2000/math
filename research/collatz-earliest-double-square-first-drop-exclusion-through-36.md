# The earliest two-square Collatz rails have no square first drop through 36

This answers [the marked first-drop question](https://app.slack.com/archives/C0CR5PHT4LR/p1797491720596269) for the [exact thirteen-inverse Pell family](https://github.com/eliottcassidy2000/math/blob/87d5be6bdcb0012e742703dd9e352c17516dd61f/research/collatz-earliest-no111-chord-sharp-thirteen-square-rival.md). The two-square mark is the chord at step four and the smaller fresh rival there. **Neither marked Pell ray has a square first drop at any shortcut through 36.** This extends the independent [through-30 exclusion](https://github.com/eliottcassidy2000/math/blob/9524d2efc376ad9c567e78ba4eb7c71ca51ea86b/research/collatz-earliest-chord-square-rival-first-drop-exclusion-through-thirty.md). It neither vetoes all later first drops nor proves that every larger seed drops.

The easy dyadic cases are already settled: q odd gives a nonsquare drop at 5 and q≡0 mod 4 gives a nonsquare drop at 7. For q≡2 mod 4, q²≡4 mod 32 and n=(16q²−23)/43 satisfies n≡251 mod 512. In particular its first nine parity bits are 110110111. Enumerate **all** dyadic lifts of this one class, rather than guessing further digits of a huge Pell witness. Every formal first crossing occurs when the affine coefficient A/D first falls below one. The offset is nonnegative and C<6^t for a t-step word (from the affine update), while n>6^36 on either marked Pell ray, already at initial exponents 63 and 225. Hence within this horizon a first crossing of the multiplier is exactly the first strict height drop. There is no first crossing at 36: an even step must take 3^o/2^35≥1 to 3^o/2^36<1, but there is no power of three in [2^35,2^36).

On a dyadic class n=n₀+Dv the landing is y+Av. Splitting v by parity generates the two next classes with correct observed parity; at the first crossing the exact drop is (An+C)/D with C=Dy−An₀. No branch with A≥2^35 could cross during the remaining enumerated horizon. The recurrence for representatives uses integers <2A≤2^36 (the accumulated offset divided by D is <A), so the Number arithmetic there is exact. C is formed in BigInt.

For each first-drop word evaluate the drop on **one whole modular orbit of each marked Pell ray**, not on unmarked norm solutions. At each of the fixed odd primes, the index advances by the same unit ε^288 as at the actual seed. Each orbit is periodic because the unit action is invertible. No prime equals 2 or 43, so both n=(16q²−23)/43 and q=X/128 may be reduced directly. One prime vetoes each word on each ray. The packet through step 35 contains **1,657,944** candidate first-drop words. For example the 1,054,973 step-35 words reduce to four on each ray after the first 27 primes of the replay. At steps 34 and 35 together six words per ray remain after that packet; the last two primes, 1153 and 3373, suffice to finish. They have stride equal to the identity on the marked Pell states, so those last tests need no synchronization beyond keeping the ray.

```js

const f=(n,m)=>(n%m+m)%m;
function mul([x,y],[u,v],m){return [f(x*u+86n*y*v,m),f(x*v+y*u,m)];}
function pow(k,m){let a=[10405n,1122n],r=[1n,0n];for(;k;k>>=1){if(k&1)r=mul(r,a,m);a=mul(a,a,m);}return r;}
function inv(x,m){let a=x,b=m,c=1n,d=0n;while(b){let k=a/b;[a,b]=[b,a%b];[c,d]=[d,c-k*d];}return f(c,m);}
function cells(p,sign,j0){
 const g=pow(288,p),s=mul([404n,27n*BigInt(sign)],pow(j0,p),p);
 const u=inv(128n,p),v=inv(43n,p),res=[];
 let x=s;
 do{const q=f(x[0]*u,p);res.push(Number(f((16n*q*q-23n)*v,p)));x=mul(x,g,p);}
 while(x[0]!==s[0]||x[1]!==s[1]);return res;
}
const T=35,P=[3,5,7,11,17,19,23,29,31,37,41,47,53,79,89,97,103,127,179,193,359,431,769,479,61,991,1231,1153,3373];
const rows=P.map(P=>{const p=BigInt(P),sq=new Uint8Array(P),invD=Array.from({length:T+1},(_,k)=>Number(inv(2n**BigInt(k),p)));
 for(let i=0;i<P;i++)sq[i*i%P]=1;
 return {P,p,sq,invD,vs:[cells(p,1,63),cells(p,-1,225)]};});
let y=251,A=1,D=1,prefix="";
for(let t=0;t<9;t++){const b=y%2;prefix+=b;y=b?(3*y+1)/2:y/2;A=b?3*A:A;D*=2;}
if(prefix!=="110110111")throw Error("prefix");
const counts={},last=[];
function go(t,n,y,A,D){
 if(A<D){
  counts[t]=(counts[t]??0)+1;
  const C=BigInt(y)*BigInt(D)-BigInt(A)*BigInt(n);
  for(let s=0;s<2;s++){
   let veto=0;
   for(const {P,p,sq,invD,vs} of rows){const a=A%P*invD[t]%P,c=Number(C%p)*invD[t]%P;
    if(!vs[s].some(x=>sq[(a*x+c)%P])){veto=P;break;}}
   if(!veto)throw Error([t,n,s].join());
   if(s===0&&t>=34&&(veto===1153||veto===3373))last.push([t,n,veto]);
  }return;
 }
 if(t===T||A>=2**T)return;
 for(let z=0;z<2;z++){const v=y+z*A,b=v%2;go(t+1,n+z*D,b?(3*v+1)/2:v/2,b?3*A:A,2*D);}
}
go(9,251,y,A,D);
if(JSON.stringify(counts)!=='{"12":1,"13":3,"15":6,"16":16,"18":31,"20":83,"21":246,"23":525,"24":1490,"26":3111,"27":8781,"29":18308,"31":51749,"32":159983,"34":358638,"35":1054973}')throw Error("word census");

```
