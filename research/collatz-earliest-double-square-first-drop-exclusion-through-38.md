# No square first drop through 38 on the step-four two-square Pell rays

Extend the [through-36 first-drop audit](collatz-earliest-double-square-first-drop-exclusion-through-36.md). For the class q≡2 mod 4, exactly **2,296,111** first-crossing words land at step 37. The old prime bank leaves only five words on each marked Pell ray. The following four primes remove them; the same veto works on both rays.

| Seed residue n mod 2^37 | Veto prime | Orbit length at that prime |
|---:|---:|---:|
| 56,531,724,539 | 101 | 17 |
| 118,561,196,283 | 1061 | 5 |
| 132,164,135,163 | 2081 | 1 |
| 64,770,126,075 | 2081 | 1 |
| 12,959,411,451 | 2689 | 2 |

There is no new first-crossing word at 38: the last step would have to be even, and the unchanged numerator must be a power of 3 in [2^37,2^38), where none occurs. On these large marked Pell rays the same positive-offset bound ensures multiplier crossing is the actual first drop. The lower bound on the seed trivially extends from 6^36 to 6^38 (the initial Pell exponents 63 and 225 give much larger seeds by the stated norm formula). No other reading after a merge is substituted for the first-drop address.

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
const T=37,P=[3,5,7,11,17,19,23,29,31,37,41,47,53,79,89,97,103,127,179,193,359,431,769,479,61,991,1231,1153,3373];
const rows=P.map(P=>{const p=BigInt(P),sq=new Uint8Array(P),invD=Array.from({length:T+1},(_,k)=>Number(inv(2n**BigInt(k),p)));
 for(let i=0;i<P;i++)sq[i*i%P]=1;
 return {P,p,sq,invD,vs:[cells(p,1,63),cells(p,-1,225)]};});
let y=251,A=1,D=1,prefix="";
for(let t=0;t<9;t++){const b=y%2;prefix+=b;y=b?(3*y+1)/2:y/2;A=b?3*A:A;D*=2;}
if(prefix!=="110110111")throw Error("prefix");
const counts={},last=[];
function go(t,n,y,A,D){
 if(A<D){
  if(t<37)return; counts[t]=(counts[t]??0)+1;
  const C=BigInt(y)*BigInt(D)-BigInt(A)*BigInt(n);
  for(let s=0;s<2;s++){
   let veto=0;
   for(const {P,p,sq,invD,vs} of rows){const a=A%P*invD[t]%P,c=Number(C%p)*invD[t]%P;
    if(!vs[s].some(x=>sq[(a*x+c)%P])){veto=P;break;}}
   if(!veto)last.push([t,n,s,A,D,String(C)]);
   
  }return;
 }
 if(t===T||A>=2**T)return;
 for(let z=0;z<2;z++){const v=y+z*A,b=v%2;go(t+1,n+z*D,b?(3*v+1)/2:v/2,b?3*A:A,2*D);}
}
go(9,251,y,A,D);
if(counts[37]!==2296111||last.length!==10)throw Error([counts,last]);
const N=30000,comp=new Uint8Array(N+1),out=[];
for(let p=2;p<=N;p++){if(comp[p])continue;if(p*p<=N)for(let j=p*p;j<=N;j+=p)comp[j]=1;
if(p===2||p===43||p===3)continue;
const P=BigInt(p),U=pow(288,P),Q=new Uint8Array(p);for(let i=0;i<p;i++)Q[i*i%p]=1;
const ns=[cells(P,1,63),cells(P,-1,225)],d=BigInt(137438953472),a=Number(94143178827n*inv(d,P)%P);
for(let j=last.length-1;j>=0;j--){const row=last[j],c=Number(f(BigInt(row[5])*inv(d,P),P));if(!ns[row[2]].some(n=>Q[(a*n+c)%p]))out.push([last.splice(j,1)[0].slice(0,3),p,ns[row[2]].length]);}
if(!last.length)break;
}if(last.length||String([...new Set(out.map(x=>x[1]))])!=="101,1061,2081,2689")throw Error([out,last]);
```
