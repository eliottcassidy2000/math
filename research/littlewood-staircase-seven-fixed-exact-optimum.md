# Seven fixed staircase reads have a unique consecutive optimum

The exact dimensionless same-location bulk slope for at most seven fixed reads is

```
9/16 + (109/90)C + (4096/2025)C² + (524288/151875)C³
= 1.615395106290… ,     C = 4/π².
```

The unique maximizer, up to reflection or translation of the marked lattice, is seven consecutive sites of types A–I–A–I–A–I–A. The gap after the fourth active is not skipped here, unlike the [six-read winner](https://github.com/eliottcassidy2000/math/blob/1fa30d3e3172ae9cefdfd0d63a3d1f05cb680f55/research/littlewood-staircase-six-fixed-exact-optimum.md). Every other seven-name layout has slope at most **1.615208494458**. By padding to a nonwinning seven-name set, any smaller fixed bank is strictly below the winner too. In comparison, [Kaczynski's seven-read feedback witness](https://github.com/eliottcassidy2000/math/blob/01db8d63449a1415ae0f35d2c3b9b4cd9b40c8ff/research/gilbreath-staircase-seven-read-septic-stencil.md) is 2.14157978517; this gives a feedback advantage of at least 0.52618 and still does not bound the unrestricted feedback optimum from above.

For the first-order score use the [odd cofactor rule](https://github.com/eliottcassidy2000/math/blob/24c9cd701acfa5ad54de183bcd17aaf34a46df5b/research/euler-staircase-five-read-reciprocal-area.md). A term with k+1 active names and k inactive names has a coefficient (-C)^k times the squared reciprocal determinant augmented by a ones column. The new k=3 term is computed by removing the ones column after subtracting the first active row. The score changes sign under simultaneous sign reversal, so the TV slope is the sum of the absolute scores of the 64 leaves whose last sign is positive, divided by 128.

The upper proof uses [unbounded gap boxes](https://github.com/eliottcassidy2000/math/blob/80c38eec964b22292e5a631a509f5cc8b4a688e2/research/littlewood-staircase-five-fixed-exact-optimum.md), now with six gap parities and the phase of the first name. Interval arithmetic uses the weaker enclosure 0.40528≤C≤0.40529. There are 5,124 visited boxes, 2,625 closed nonwinners, and one consecutive winner. No box exceeds the cutoff without being resolved; the largest gap split off is 17. Thus this is an upper bound over arbitrary integer separations rather than over a selected window. The zero-crossing check for the winner uses the narrower enclosure 0.40528473≤C≤0.40528474, implied by 3.14159265<π<3.14159266. In particular it certifies the small but positive all-plus leaf (raw score about 0.0000360882). All 64 signs check without a zero contingency. The slope at the lower endpoint of this enclosure is already above 1.61539.

This solves the fixed bulk-derivative placement problem for seven sites, not the actual-prime problem. Use the corrected full squared Wallis amplitude to convert a dimensionless slope to total variation.

## Upper replay

```js

const T=10n**12n;
const flo=(x,y)=>x>=0n?x/y:-((-x+y-1n)/y), cei=(x,y)=>-flo(-x,y);
const plus=(a,b)=>[a[0]+b[0],a[1]+b[1]], neg=a=>[-a[1],-a[0]], sub=(a,b)=>plus(a,neg(b));
const min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y);
const mul=(a,b)=>{const q=a.flatMap(x=>b.map(y=>x*y));return [flo(min(q),T),cei(max(q),T)];};
const sq=a=>{const l=a[0]*a[0],u=a[1]*a[1];return [a[0]<=0n&&a[1]>=0n?0n:flo(min([l,u]),T),cei(max([l,u]),T)];};
const C=[40528n*T/100000n,40529n*T/100000n], threshold=16153n*T/10000n;
const hits=[],left=[];let n=0,closed=0,winner=0,best=0n,split=0;
function upper(g,A,B){
 const R={};for(const a of A)for(const b of B){let l=0,u=0;for(let k=Math.min(a,b);k<Math.max(a,b);k++){l+=g[k][0];u+=g[k][1];}const z=[u===Infinity?0n:flo(T,BigInt(u)),cei(T,BigInt(l))];R[a+','+b]=a>b?z:neg(z);}
 const b=(i,j)=>R[i+','+j], q=[];
 for(let i=0;i<A.length;i++)for(let k=i+1;k<A.length;k++)for(const j of B)
 q.push([[A[i],A[k],j],neg(mul(C,sq(sub(b(A[i],j),b(A[k],j)))))]);
 for(let aa=0;aa<A.length;aa++)for(let cc=aa+1;cc<A.length;cc++)for(let dd=cc+1;dd<A.length;dd++)for(let jj=0;jj<B.length;jj++)for(let ll=jj+1;ll<B.length;ll++){const [a,c,d]=[A[aa],A[cc],A[dd]],[j,l]=[B[jj],B[ll]];const D=sub(mul(sub(b(c,j),b(a,j)),sub(b(d,l),b(a,l))),mul(sub(b(d,j),b(a,j)),sub(b(c,l),b(a,l))));q.push([[a,c,d,j,l],mul(sq(C),sq(D))]);}
 if(A.length===4&&B.length===3){
 const rows=A.slice(1).map(a=>B.map(j=>sub(b(a,j),b(A[0],j))));
 const p=(i,j,k)=>mul(rows[0][i],mul(rows[1][j],rows[2][k]));
 const det=sub(plus(plus(p(0,1,2),p(1,2,0)),p(2,0,1)),plus(plus(p(2,1,0),p(0,2,1)),p(1,0,2)));
 q.push([[0,1,2,3,4,5,6],neg(mul(mul(sq(C),C),sq(det)))]);
 }
 let s=0n;for(let h=0;h<64;h++){const a=BigInt(A.reduce((x,i)=>x+(h>>i&1?-1:1),0))*T;let z=[a,a];for(const [w,v] of q){let e=1;for(const k of w)if(h>>k&1)e=-e;z=plus(z,e===1?v:neg(v));}s+=max([-z[0],z[1]]);}return cei(s,128n);
}
function close(g,A,B){
 n++;
 if(g.every(a=>a[0]===a[1])){const w={A,g:g.map(a=>a[0]),v:String(upper(g,A,B))};if(BigInt(w.v)>=threshold){winner++; hits.push(w); return;}}
 const y=upper(g,A,B);
 if(y<threshold){closed++;best=max([best,y]);return;}
 let i=-1;for(let j=0;j<6;j++)if(g[j][1]===Infinity&&(i<0||g[j][0]<g[i][0]))i=j;
 if(i<0||g[i][0]>81){left.push({g,A,y:String(y)});return;}
 const p=g[i][0];split=Math.max(split,p);const h=g.slice();h[i]=[p,p];close(h,A,B);h[i]=[p+2,Infinity];close(h,A,B);
}
for(let m=0;m<128;m++){const p=m&1, lo=Array.from({length:6},(_,i)=>(m>>(i+1)&1)?1:2);let a=p,A=[],B=[];for(let k=0;k<7;k++){(a%2?B:A).push(k);a+=lo[k]??0;}close(lo.map(x=>[x,Infinity]),A,B);}

console.log(n,closed,winner,split,String(best),String(T),JSON.stringify(hits),JSON.stringify(left.slice(0,10)),left.length);

if(left.length||winner!==1||hits[0].A.join(",")!=="0,2,4,6"||hits[0].g.join(",")!=="1,1,1,1,1,1"||n!==5124||closed!==2625||split!==17||best!==1615208494458n)throw Error("certificate");
```

## Winning bank polynomial

```js
const D=15n,U=100000000n, C0=40528473n,C1=40528474n;
function subsets(a,k){const r=[];function rec(i,w){if(w.length===k){r.push(w);return;}for(;i<=a.length-k+w.length;i++)rec(i+1,[...w,a[i]]);}rec(0,[]);return r;}
function det(A){return A.length===1?A[0][0]:A[0].reduce((s,x,i)=>s+(-1n)**BigInt(i)*x*det(A.slice(1).map(r=>r.filter((_,k)=>k!==i))),0n);}
const terms=[];for(let k=0;k<=3;k++)for(const A of subsets([0,2,4,6],k+1))for(const B of subsets([1,3,5],k)){const w=det(A.map(a=>[1n,...B.map(j=>D/BigInt(a-j))]));terms.push([k,[...A,...B],(-1n)**BigInt(k)*w*w]);}
const F=[0n,0n,0n,0n];let nz=0;
for(let h=0;h<64;h++){const s=[0n,0n,0n,0n];for(const [k,A,t] of terms){let a=t;for(const i of A)if(h>>i&1)a=-a;s[k]+=a;}
 let lo=0n,hi=0n;
 for(let k=0;k<=3;k++){const q=BigInt(k),f=(U*D*D)**(3n-q);lo+=s[k]*f*(s[k]>=0n?C0:C1)**q;hi+=s[k]*f*(s[k]>=0n?C1:C0)**q;}
 const sign=lo>0n?1n:hi<0n?-1n:lo===0n&&hi===0n?0n:null;
 if(sign===null)throw Error("uncertain leaf");if(sign)nz++;for(let k=0;k<=3;k++)F[k]+=sign*s[k];
}
function gcd(a,b){return b?gcd(b,a%b):a<0n?-a:a;}
const out=F.map((a,k)=>{const b=128n*D**BigInt(2*k),g=gcd(a,b);return [String(a/g),String(b/g)];});
console.log(JSON.stringify({out,F:F.map(String),nz}));
if(F.join()!=="72,34880,13107200,5033164800"||nz!==64)throw Error("winning certificate");
```
