# The depth-118 ninth cooling minimum survives relaxing the eighth cap

**FINITE-EXACT** for the seven named synthetic prefix tapes. The previously [greedy extension](https://github.com/eliottcassidy2000/math/blob/74cd8cf05f35475423b429553ea421a2d641d700/research/erdos-gilbreath-depth118-persistent-cooling-through-thirteen.md) starts inside the [unique seventh/eighth horizon](https://github.com/eliottcassidy2000/abstract-structures/blob/dafa22c1464de4c5a916123306d829c8c93f3e3e/abstract-concepts/gilbreath-depth118-seventh-eighth-joint-cooling-aperture.md). Here allow the eighth half-gap to be **two million larger**: seventh half-gap ≤200,000,000 and eighth ≤20,492,146,037. Require all three consecutive terminal half-heights at marks 7, 8, 9 to be ≤1 and each append to pass the wheel.

There are **1,239** integer-cold eighth completions of admissible seventh gaps, and **367** pass the eighth wheel. The least possible ninth half-gap across all 367 still equals **1,097,971,331,520**, at the same unique seventh/eighth prefix. In that full enlarged rectangle just four distinct prefixes have a least admissible ninth gap within 10,000 of the best:
```
seventh        eighth          first ninth
184046565     20490146037     1097971331520
184046571     20490146043     1097971331527
184046571     20490146044     1097971331654
184046565     20490146041     1097971332009
```
The other prefixes therefore cannot improve the greedy ninth result in this enlarged window, but the second prefix is only seven units worse. This is a joint finite optimum at nine, not a general assertion that greedy cooling is optimal.

At each step the clipped backward aperture enumerates the attainable seventh/eighth inputs exactly. For the ninth search, monotonicity of the forward reachable interval gives the first possible cold input by binary search; discard a prefix if that first input already exceeds the bound. Intersect the exact inverse aperture with the remaining short search window and test the full prime wheel. All arithmetic is exact. These are still synthetic offsets; integer cooling and congruential admissibility do not realize a consecutive prime tape.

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
const primes=Array.from({length:old.length+11},(_,i)=>i+1)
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

function mincool(v){const low=x=>v.reduce((I,b)=>image(I,b),[1n,x])[0];let l=0n,u=1n;while(low(u)>1n)u*=2n;while(u-l>1n){const n=(u+l)/2n;if(low(n)<=1n)u=n;else l=n;}return u;}
const U=20490146037n+2000000n,X=200000000n;
const rows=[]; let n8=0,n8raw=0,best=1097971331520n; const top=[];
for(const B of spans){
 const A=old.concat(B.map(x=>old.at(-1)+BigInt(x))),W=wheel(A);
 const V=B.reduce((v,x,i)=>adv(v,BigInt(x-(B[i-1]??0))/2n),base);
 for(const [a,b] of inv(V,[1n,X]))for(let x=a;x<=b;x++){
  const x7=A.at(-1)+2n*x;if(!ok(W,x7))continue;
  const Q=adv(V,x),W2=wheel([...A,x7]);
  for(const [c,d] of inv(Q,[1n,U]))for(let y=c;y<=d;y++){
   n8raw++;
   const x8=x7+2n*y;if(!ok(W2,x8))continue;
   n8++;
   const T=adv(Q,y),K=wheel([...A,x7,x8]),z=mincool(T);
   if(z>best+10000n)continue;
   let ans=null;
   let limit=best+10000n;
   for(const [e,f] of inv(T,[z,limit])){for(let k=e;k<=f;k++)if(ok(K,x8+2n*k)){ans=k;break;}if(ans!==null)break;}
   if(ans===null)continue;
   top.push([String(ans),String(x),String(y)]);if(ans>best) continue; best=ans;rows.push([B,String(x),String(y),String(z),String(ans)]);
  }
 }
}
top.sort((a,b)=>BigInt(a[0])<BigInt(b[0])?-1:BigInt(a[0])>BigInt(b[0])?1:0);if(JSON.stringify([n8raw,n8,String(best),rows,top])!=="[1239,367,\"1097971331520\",[[[6,56,60,90,114,132],\"184046565\",\"20490146037\",\"1097971331520\",\"1097971331520\"]],[[\"1097971331520\",\"184046565\",\"20490146037\"],[\"1097971331527\",\"184046571\",\"20490146043\"],[\"1097971331654\",\"184046571\",\"20490146044\"],[\"1097971332009\",\"184046565\",\"20490146041\"]]]") throw Error("replay");

```
