# No landing-13 square source through length 80 on the marked 5/13 ray

Keep the [positive integral 5/13 ray realizing all 9,365 corridor addresses and every finite ternary refinement](https://github.com/eliottcassidy2000/math/blob/881cf35401ac01c727a56b66ac2c2b1c644f88c5/research/collatz-depth64-all-9365-pin12-words-and-sharp-71-double-square-joins.md). On the entire named ray, **no smaller fresh square source at landing 13 occurs within 80 inverse steps**. Neither of the length-71 overlap cylinders is imposed. Unlike scans of named prefixes or of those two cylinders, this covers arbitrary inverse words and arbitrary ternary addresses on this particular integral ray, *at landing 13 only*. Other integral rays are not excluded.

Hardy's [stationary calculation at 68](https://github.com/eliottcassidy2000/math/blob/265a689a03ca8971f9946771c9e79d7c5f64412b/research/hardy-collatz-landing13-all-25-length68-tapes-stationary-pell-veto.md) catches all 25 formal tapes, and its smaller 13/97 bank catches the seven from the free joint-chord sieve. For the longer test, use the [same affine OEO census](https://github.com/eliottcassidy2000/math/blob/dec7a94aa2b196d5cf44dbb82f1b461ca4ba25d6/research/collatz-landing13-square-source-through-67-seven-formal-68-candidates.md): through 64 there is no formal candidate, and an even square can be shortened to an odd one by removing final EE pairs without changing freshness. The complete counts at 65–80 are

`1, 1, 1, 25, 26, 353, 380, 408, 4117, 4554, 5021, 41896, 47415, 53464, 389990, 450066.`

On the representative times U^(203925+tH/8192), H=15290200741155840000000, each stationary prime gives a single seed residue for the entire ray. Stationary primes through **149** kill everything in this scan except one tape at 79. The same stride mod **31** visits four norm states but only two seed residues, 21 and 24. The last tape's respective endpoints are 30 and 23, both nonsquares. A fixed single-state read at 241 also rejects it (endpoint 69), but the moving two-residue read at 31 avoids increasing the prime cap.

The ordinary shared joins are unchanged. This proves no general descent and does not claim square-source exclusion on the coarser 12/13 branch.

```js

const min=27584393904123n,n0=1019n, G=512n*3n**14n;
const P=Array.from({length:100},(_,i)=>3n**BigInt(i)),Q=P.map((_,i)=>2n**BigInt(i));
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const A0=[
 ["1101101101011",[5,10,12,13]],["1101101101101",[5,8,10]]
];
function run(word,keep,Lstart,Llast) {
 let a=1n,b=1n,c=0n,out=[];
 for(let j=1;j<=13;j++){
  const odd=word[j-1]==="1";
  if(odd){a*=3n;c=3n*c+b;}
  b*=2n;
  if(!keep.includes(j))continue;
  for(let L=Lstart;L<=Llast;L++){
   let visits=0,hits=[];
   const R=L-3;
   function go(k,h,C,s){
    visits++;
    const A=a*Q[k],D=b*P[h], t=R-k;
    if((A*n0+C)%gcd(A*G,D)!==0n)return;
    const Z=D*P[t];
    const d=8n*A*Q[t]-9n*Z, v=8n*(C+D)*Q[t]-15n*Z;
    if(d>=0n&&d*min+v>=0n)return;
    if(k===R) {
     const CC=8n*C-7n*D, DD=9n*D, AA=8n*A;
     if((AA*n0+CC)%gcd(AA*G,DD)===0n)leaf(L,s+'OEO',AA,CC,DD);
     return;
    }
    if(k||odd)go(k+1,h,2n*C,s+"E");
    if(k||!odd)go(k+1,h+1,2n*C-D,s+"O");
   }
   go(0,0,c,"");
   if(hits.length){out.push({j,L,visits,hits});}
   if(L===Llast&&!hits.length)out.push({j,L,visits,hits});
  }
 }
 return out;
}

const mod=(a,m)=>(a%m+m)%m,D=125995n,H=15290200741155840000000n;
const BetaPoint=[18008697289626458961461397250n,50734763773610780517650785n];
function unit(){const s=354n;let P=0n,Q=1n,h=1n,H=0n,k=0n,K=1n;
 for(;;){const a=(P+s)/Q;[h,H]=[a*h+H,h];[k,K]=[a*k+K,k];
  if(h*h-D*k*k===1n)return [h,k];P=a*Q-P;Q=(D-P*P)/Q;}}
function mul([a,b],[c,d],p){return [mod(a*c+D*b*d,p),mod(a*d+b*c,p)];}
function pow(x,k,p){let a=[1n,0n];for(;k;k>>=1n,x=mul(x,x,p))if(k&1n)a=mul(a,x,p);return a;}
const zp=(x,e,p)=>pow([x,0n],e,p)[0],U=unit();

const stride=H/8192n;
function orbit(p){
 const g=pow(U,stride,p),s=mul(BetaPoint,pow(U,203925n,p),p);
 const seeds=new Set();
 const invY=zp(80n,p-2n,p),invX=zp(27875n,p-2n,p);
 let z=s;do{const beta=z[1]*invY%p;
  seeds.add(mod((8192n*beta**2n-44143n)*invX,p));z=mul(z,g,p);
 }while(z.join()!==s.join());
 return {g,seeds};
}
const bank=[];
for(let q=7;q<=149;q++){
 if(Array.from({length:Math.floor(Math.sqrt(q))-1},(_,i)=>i+2).some(d=>q%d===0))continue;
 const p=BigInt(q),g=pow(U,stride,p);
 if(g.join()!=="1,0"&&q!==31)continue;
 const sq=new Set();for(let y=0n;y<p;y++)sq.add(y*y%p);
 bank.push([p,[...orbit(p).seeds],sq]);
}
let stats=new Map;
function leaf(L,w,A,C,D){
 const row=stats.get(L)??{n:0,miss:[],maxp:0};row.n++;
 const hit=bank.find(([p,ss,S])=>ss.every(x=>!S.has(mod((A*x+C)*D,p))));
 if(hit)row.maxp=Math.max(row.maxp,Number(hit[0]));
 else row.miss.push([w,String(A),String(C),String(D)]);
 stats.set(L,row);
}

for(let L=65;L<=80;L++)run("1101101101011",[13],L,L);
if([...stats.values()].map(z=>z.n).join()!=="1,1,1,25,26,353,380,408,4117,4554,5021,41896,47415,53464,389990,450066")throw Error('census');
if([...stats.values()].some(z=>z.miss.length)||[...orbit(31n).seeds].join()!=="21,24")throw Error('sieve');
```
