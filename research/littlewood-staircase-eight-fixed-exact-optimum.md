# Exact eight-fixed-read staircase optimum

In the common-location bulk derivative model the unique optimal fixed eight-name bank, up to translation and reflection of the marked lattice, is active {0,2,4,6,8}, inactive {1,3,5}. Its dimensionless TV slope is

    43/64 + (91687/88200)C + (1259312/496125)C² + (60030976/22325625)C³
    = 1.689112107193…,   C=4/π².

Every other placement is below 1.6890, including arbitrary gaps. Padding a smaller bank to a nonwinner proves strict suboptimality below eight reads. As at [six reads](https://github.com/eliottcassidy2000/math/blob/1fa30d3e3172ae9cefdfd0d63a3d1f05cb680f55/research/littlewood-staircase-six-fixed-exact-optimum.md), the winning layout skips the terminal separator, unlike the [consecutive seven-read optimum](https://github.com/eliottcassidy2000/math/blob/d023ae57fef668b1fda98eccc1d04c64ab416cc1/research/littlewood-staircase-seven-fixed-exact-optimum.md).

The interval method enumerates the first sheet and all seven gap parities. All other distances are sums of gaps. Bound each derivative coefficient by interval arithmetic: singleton, AAI triple, and all 3A/2I and 4A/3I subsets (no eighth-order term). For a box, twice the coefficient midpoints make a Walsh transform giving twice the central leaf scores. The error interval for each such score has radius half the sum of coefficient widths, independently of the signs. Taking absolute values gives the rigorous leaf-sum upper bound without a floating-point search.

The main tree visits 74,852 boxes and closes 37,550 nonwinners. It retains two reflected winning singletons and two unresolved tails, both seven consecutive sites plus a distant active endpoint at an even gap ≥102. The separate endpoint checks close these tails at 124 and 142, respectively, after testing the intervening even gaps. All 128 reference-positive leaf signs at the winning layout are certified in the narrow interval 0.40528473≤C≤0.40528474. This proves an unrestricted fixed placement optimum, not an adaptive optimum or a prime-run estimate. Use the corrected full bulk amplitude when converting to TV.

## Exact upper replay

```js

const T=10n**12n;
const flo=(x,y)=>x>=0n?x/y:-((-x+y-1n)/y), cei=(x,y)=>-flo(-x,y);
const plus=(a,b)=>[a[0]+b[0],a[1]+b[1]], neg=a=>[-a[1],-a[0]], sub=(a,b)=>plus(a,neg(b));
const min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y);
const mul=(a,b)=>{const q=a.flatMap(x=>b.map(y=>x*y));return [flo(min(q),T),cei(max(q),T)];};
const sq=a=>{const l=a[0]*a[0],u=a[1]*a[1];return [a[0]<=0n&&a[1]>=0n?0n:flo(min([l,u]),T),cei(max([l,u]),T)];};
const C=[40528n*T/100000n,40529n*T/100000n], threshold=16890n*T/10000n;
const hits=[],left=[];let n=0,closed=0,winner=0,best=0n,split=0;
function upper(g,A,B){
 const R={};for(const a of A)for(const b of B){let l=0,u=0;for(let k=Math.min(a,b);k<Math.max(a,b);k++){l+=g[k][0];u+=g[k][1];}const z=[u===Infinity?0n:flo(T,BigInt(u)),cei(T,BigInt(l))];R[a+','+b]=a>b?z:neg(z);}
 const b=(i,j)=>R[i+','+j], q=[];
 for(let i=0;i<A.length;i++)for(let k=i+1;k<A.length;k++)for(const j of B)
 q.push([[A[i],A[k],j],neg(mul(C,sq(sub(b(A[i],j),b(A[k],j)))))]);
 for(let aa=0;aa<A.length;aa++)for(let cc=aa+1;cc<A.length;cc++)for(let dd=cc+1;dd<A.length;dd++)for(let jj=0;jj<B.length;jj++)for(let ll=jj+1;ll<B.length;ll++){const [a,c,d]=[A[aa],A[cc],A[dd]],[j,l]=[B[jj],B[ll]];const D=sub(mul(sub(b(c,j),b(a,j)),sub(b(d,l),b(a,l))),mul(sub(b(d,j),b(a,j)),sub(b(c,l),b(a,l))));q.push([[a,c,d,j,l],mul(sq(C),sq(D))]);}
 function subm(a,k){let r=[];function f(i,w){if(w.length===k){r.push(w);return;}for(;i<=a.length-k+w.length;i++)f(i+1,[...w,a[i]]);}f(0,[]);return r;}
 for(const U of subm(A,4))for(const V of subm(B,3)){
 const rows=U.slice(1).map(a=>V.map(j=>sub(b(a,j),b(U[0],j))));
 const p=(i,j,k)=>mul(rows[0][i],mul(rows[1][j],rows[2][k]));
 const det=sub(plus(plus(p(0,1,2),p(1,2,0)),p(2,0,1)),plus(plus(p(2,1,0),p(0,2,1)),p(1,0,2)));
 q.push([[...U,...V],neg(mul(mul(sq(C),C),sq(det)))]);
 }
 for(const a of A)q.push([[a],[T,T]]);
 const F=Array(128).fill(0n);let wid=0n;
 for(const [w,[a,b]] of q){F[w.reduce((y,x)=>y|(1<<x),0)&127]+=a+b;wid+=b-a;}
 for(let h=1;h<128;h*=2)for(let i=0;i<128;i+=2*h)for(let j=i;j<i+h;j++){const a=F[j],b=F[j+h];F[j]=a+b;F[j+h]=a-b;}
 let s=F.reduce((a,b)=>a+(b<0n?-b:b),128n*wid);return cei(s,512n);
}
function close(g,A,B){
 n++;if(n>100000)throw Error('more than 100k');
 if(g.every(a=>a[0]===a[1])){const w={A,g:g.map(a=>a[0]),v:String(upper(g,A,B))};if(BigInt(w.v)>=threshold){winner++; hits.push(w); return;}}
 const y=upper(g,A,B);
 if(y<threshold){closed++;best=max([best,y]);return;}
 let i=-1;for(let j=0;j<7;j++)if(g[j][1]===Infinity&&(i<0||g[j][0]<g[i][0]))i=j;
 if(i<0||g[i][0]>101){left.push({g,A,y:String(y)});return;}
 const p=g[i][0];split=Math.max(split,p);const h=g.slice();h[i]=[p,p];close(h,A,B);h[i]=[p+2,Infinity];close(h,A,B);
}
for(let m=0;m<256;m++){const p=m&1, lo=Array.from({length:7},(_,i)=>(m>>(i+1)&1)?1:2);let a=p,A=[],B=[];for(let k=0;k<8;k++){(a%2?B:A).push(k);a+=lo[k]??0;}close(lo.map(x=>[x,Infinity]),A,B);}

console.log(n,closed,winner,split,String(best),String(T),JSON.stringify(hits),JSON.stringify(left.slice(0,10)),left.length);

if(n!==74852||closed!==37550||winner!==2||split!==100||best!==1688998204767n||left.length!==2)throw Error("boxes");
const key=(a,g)=>a.join(",")+":"+g.join(",");
if(hits.map(x=>key(x.A,x.g)).sort().join(";")!=="0,1,3,5,7:2,1,1,1,1,1,1;0,2,4,6,7:1,1,1,1,1,1,2")throw Error("winner");
if(left.map(x=>key(x.A,x.g.map(a=>a[0]))).sort().join(";")!=="0,1,3,5,7:102,1,1,1,1,1,1;0,2,4,6,7:1,1,1,1,1,1,102")throw Error("tails");

for(let rev=0;rev<=1;rev++){
 const A=rev?[0,1,3,5,7]:[0,2,4,6,7], B=Array.from({length:8},(_,i)=>i).filter(i=>!A.includes(i)), pos=rev?0:6;
 let p=102, high=0n, old=0n;
 for(;;p+=2){const g=Array.from({length:7},(_,j)=>j===pos?[p,Infinity]:[1,1]);const y=upper(g,A,B);if(y<threshold){if(p!==(rev?142:124)||y!==(rev?1688664976201n:1688536742254n))throw Error("tail endpoint");break;}g[pos]=[p,p];let x=upper(g,A,B);if(x>=threshold||p>400)throw Error("tail");high=max([high,x]);}
}

```

## Winning-bank replay

```js

const D=105n,U=100000000n, C0=40528473n,C1=40528474n;
function subsets(a,k){const r=[];function rec(i,w){if(w.length===k){r.push(w);return;}for(;i<=a.length-k+w.length;i++)rec(i+1,[...w,a[i]]);}rec(0,[]);return r;}
function det(A){return A.length===1?A[0][0]:A[0].reduce((s,x,i)=>s+(-1n)**BigInt(i)*x*det(A.slice(1).map(r=>r.filter((_,k)=>k!==i))),0n);}
const terms=[];for(let k=0;k<=3;k++)for(const A of subsets([0,2,4,6,8],k+1))for(const B of subsets([1,3,5],k)){const w=det(A.map(a=>[1n,...B.map(j=>D/BigInt(a-j))]));terms.push([k,[...A,...B],(-1n)**BigInt(k)*w*w]);}
const F=[0n,0n,0n,0n];let nz=0;
for(let h=0;h<128;h++){const s=[0n,0n,0n,0n];for(const [k,A,t] of terms){let a=t;for(const i of A)if(h>>i&1)a=-a;s[k]+=a;}
 let lo=0n,hi=0n;
 for(let k=0;k<=3;k++){const q=BigInt(k),f=(U*D*D)**(3n-q);lo+=s[k]*f*(s[k]>=0n?C0:C1)**q;hi+=s[k]*f*(s[k]>=0n?C1:C0)**q;}
 const sign=lo>0n?1n:hi<0n?-1n:lo===0n&&hi===0n?0n:null;
 if(sign===null)throw Error("uncertain leaf");if(sign)nz++;for(let k=0;k<=3;k++)F[k]+=sign*s[k];
}
function gcd(a,b){return b?gcd(b,a%b):a<0n?-a:a;}
const out=F.map((a,k)=>{const b=256n*D**BigInt(2*k),g=gcd(a,b);return [String(a/g),String(b/g)];});
console.log(JSON.stringify({out,F:F.map(String),nz}));

if(F.join()!=="172,2933984,78984048640,922459989606400"||nz!==128)throw Error("winning sums");
```
