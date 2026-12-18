# The unique depth-118 joint cooling can persist, but not with short gaps

**FINITE-EXACT.** Start from the unique wheel-admissible cold seventh/eighth pair in the [named horizon](https://github.com/eliottcassidy2000/abstract-structures/blob/dafa22c1464de4c5a916123306d829c8c93f3e3e/abstract-concepts/gilbreath-depth118-seventh-eighth-joint-cooling-aperture.md): six short marks (6,56,60,90,114,132), followed by half-gaps 184,046,565 and 20,490,146,037. Find the least admissible gap that keeps the terminal value ≤1 and repeat on that exact chosen tape. This retains cooling at every mark through 13.

| Appended mark | First cooling half-gap, ignoring the wheel | First half-gap that also passes the wheel | Terminal half-height |
|---:|---:|---:|---:|
| 9 | 1,097,971,331,520 | 1,097,971,331,520 | 1 |
| 10 | 38,062,931,313,211 | 38,062,931,313,217 | 1 |
| 11 | 965,901,008,490,352 | 965,901,008,490,353 | 0 |
| 12 | 19,172,604,172,927,500 | 19,172,604,172,927,500 | 1 |
| 13 | 309,297,360,508,213,118 | 309,297,360,508,213,119 | 0 |

The ninth result is a sharp statement over the entire previous two-gap horizon, because that horizon supplied just one admissible pair. There is no continuously cooled ninth mark below 1,097,971,331,520 there. The later rows certify the *greedy continuation*, not a joint optimum when earlier half-gaps are permitted to vary. All congruence checks use the full tape and offsets as BigInt. Nothing here asserts simultaneous prime realization, consecutive gaps, or a result on the prime-2 boundary.

For the lower certificate at each stage, the **forward** interval alone suffices: successive folds carry [1,X] to an exact interval, so its lower endpoint crosses one at the first attainable X. Doubling and binary search on these scalar interval endpoints take logarithmically many passes, without a potentially huge inverse list. Then clip the backward aperture to the first 10,001 possible input heights and test actual members against the prime wheel, proving the first legal entry in each row. This separates the cost of finding a cold input from the cost of proving all smaller inputs fail.

```js
const spans=[[6,56,60,90,114,116],[6,56,60,90,114,132],
 [6,56,60,90,114,134],[6,56,60,90,114,144],
 [6,56,60,90,116,132],[6,56,60,90,116,134],[6,56,60,90,116,144]];
const sign="010000010000111101010010100110101011011010110110110101011010001001110011010110010000010011010101001101110110010000010";
const F=[108,107,89,88,68,67,51,49,48,47,44,43,41,2];
let H=(1n<<118n)+1n,E=0n,u=0n,old=[2n*H,u];
for(let i=0;i<sign.length;i++){
 const p=117-i,b=1n<<BigInt(p);
 H+=(sign[i]==="1"?1n:-1n)*(b+E);u-=2n*H;old.push(u);
 if(F.includes(p))E+=b;
}
old.reverse();
const ab=x=>x<0n?-x:x, mx=(a,b)=>a>b?a:b,mi=(a,b)=>a<b?a:b;
const primes=Array.from({length:old.length+13},(_,i)=>i+1)
 .filter(p=>p>=2&&!Array.from({length:Math.floor(Math.sqrt(p))-1},(_,j)=>j+2)
 .some(d=>p%d===0)).map(BigInt);
function image([l,r],a){
 return a<=l?[l-a,r-a]:a>=r?[a-r,a-l]:[0n,mx(r-a,a-l)];
}
function inv(v,range){
 let W=[range];for(const a of v)W.push(image(W.at(-1),a));
 let I=W.at(-1)[0]>1n?[]:[[W.at(-1)[0],mi(1n,W.at(-1)[1])]];
 for(let i=v.length-1;i>=0&&I.length;i--){
   const a=v[i],[L,R]=W[i],J=[];
   for(const [l,r] of I)for(const [x,y] of [[a-r,a-l],[a+l,a+r]])
     if(mx(L,x)<=mi(R,y))J.push([mx(L,x),mi(R,y)]);
   J.sort((a,b)=>a[0]<b[0]?-1:a[0]>b[0]?1:0);I=[];
   for(const [l,r] of J){let p=I.at(-1);
     if(p&&p[1]+1n>=l)p[1]=mx(p[1],r);else I.push([l,r]);}
 }
 return I;
}
function adv(v,g){const a=[g];for(const x of v)a.push(ab(a.at(-1)-x));return a;}
const mod=(n,p)=>(n%p+p)%p;
function wheel(A){
 return primes.flatMap(p=>{
   const S=new Set(A.map(x=>mod(x,p)));
   if(S.size===Number(p))throw Error("prefix already vetoed");
   if(S.size!==Number(p)-1)return [];
   let r=0n;while(S.has(r))r++;return [[p,r]];
 });
}
const ok=(W,x)=>W.every(([p,r])=>mod(x,p)!==r);
let base=[];for(let i=1;i<old.length;i++)base=adv(base,(old[i]-old[i-1])/2n);

const B=spans[1], A=old.concat(B.map(x=>old.at(-1)+BigInt(x)));
let V=B.reduce((v,x,i)=>adv(v,BigInt(x-(B[i-1]??0))/2n),base);
for(const x of [184046565n,20490146037n]){V=adv(V,x);A.push(A.at(-1)+2n*x);}
function mincool(v){const low=x=>v.reduce((I,b)=>image(I,b),[1n,x])[0];let l=0n,u=1n;while(low(u)>1n)u*=2n;while(u-l>1n){const n=(u+l)/2n;if(low(n)<=1n)u=n;else l=n;}return u;}
const R=[];
for(let h=9;h<=13;h++){
 const m=mincool(V),W=wheel(A);let hit=null;
 for(const [a,b] of inv(V,[m,m+10000n])){for(let x=a;x<=b;x++){if(ok(W,A.at(-1)+2n*x)){hit=x;break;}}if(hit!==null)break;}
 R.push([h,String(m),String(hit),hit===null?"":String(adv(V,hit).at(-1))]);
 if(hit===null)break;
 V=adv(V,hit);A.push(A.at(-1)+2n*hit);
}
if(JSON.stringify(R)!=="[[9,\"1097971331520\",\"1097971331520\",\"1\"],[10,\"38062931313211\",\"38062931313217\",\"1\"],[11,\"965901008490352\",\"965901008490353\",\"0\"],[12,\"19172604172927500\",\"19172604172927500\",\"1\"],[13,\"309297360508213118\",\"309297360508213119\",\"0\"]]")throw Error("replay");
```
