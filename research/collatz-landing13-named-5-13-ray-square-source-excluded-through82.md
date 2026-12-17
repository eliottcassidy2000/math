# Landing 13: the whole named 5/13 ray excludes square sources through 82

Extend the [whole named 5/13 ray's exclusion through 80](https://github.com/eliottcassidy2000/math/blob/d60cc5916eda6c562cfed677f784c2b1762798f6/research/collatz-landing13-all-square-sources-excluded-through80-on-shared-chord-ray.md), not just the two length-71 join cylinders. As before, it covers arbitrary inverse tapes into landing 13 on that one integral ray, with the original seed floor and missed phase. The [all-integral-orbit exclusion](https://github.com/eliottcassidy2000/math/blob/7522b5710bf73cd658dc4f9bb393da989dc39f9b/research/collatz-landing13-all-integral-5-13-orbits-square-source-excluded-through80.md) is only asserted through 80.

At lengths 81 and 82 there are respectively 2,893,743 and 3,411,094 formal OEO tapes after the affine floor and legality relaxation. Stationary primes through 149 and the moving orbit mod 31 leave only five and one tapes. Checking the entire local orbit at primes 241, 199, 17, 227 and 191 forces the five length-81 endpoints to nonsquares (197), (198), (14), (135), and (165 or 31), respectively. At length 82 the lone tape has endpoint 3 mod 17 on both local states. These are same-exponent tests, not independent conditions on candidate Pell points.

Thus neither of the two new lengths carries a fresh smaller square source on this ray. The ordinary shared joins still stand.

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

for(let L=81;L<=82;L++)run("1101101101011",[13],L,L);
const ps=[17n,191n,199n,227n,241n];
const missing=[...stats.values()].flatMap(z=>z.miss);
if([...stats.values()].map(z=>[z.n,z.miss.length].join(':')).join()!=="2893743:5,3411094:1")throw Error('counts');
const first=missing.map(([w,aa,cc,dd])=>{
 const [A,C,D0]=[aa,cc,dd].map(BigInt);
 return ps.find(p=>[...orbit(p).seeds].every(x=>zp(mod((A*x+C)*D0,p),(p-1n)/2n,p)===p-1n));
});
if(first.join()!=="241,199,17,227,191,17")throw Error('moving orbit bank');

```
