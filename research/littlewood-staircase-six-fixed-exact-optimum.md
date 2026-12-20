# The six-fixed-read staircase optimum has one terminal gap of two

The [five-fixed interval certificate](https://github.com/eliottcassidy2000/math/blob/80c38eec964b22292e5a631a509f5cc8b4a688e2/research/littlewood-staircase-five-fixed-exact-optimum.md) extends to six named reads in the same-location bulk derivative model. The unique maximizing fixed bank, up to translation preserving the marked sheet and reflection, is Shannon's active set **0,2,4,6** with inactive set **1,3**. Its exact normalized slope is

```
5/8 + (257/225) C + (896/675) C² = 1.3059594844… , C=4/π².
```

[Shannon's integer leaf certificate](https://github.com/eliottcassidy2000/math/blob/cd798e1719dcf2a7493c7c7aebfd078d2a5bb649/research/shannon-staircase-fixed-two-actives-budget-and-six-read-witness.md) already supplies the lower bound. The new upper certificate covers arbitrary separations. Every other bank is at most **1.305888447512**, below the winning slope even using the lower endpoint C=0.40528. Adding extraneous reads can only improve information, so the result covers at most six fixed reads too; any smaller bank can be padded to a nonwinning six-set and is strictly worse.

As before, enumerate the first type and the five gap parities. Keep every unbounded gap as an interval with upper endpoint infinity. For each of the 32 sign words with the last sign positive, sum intervals for all singleton, cubic and quintic terms using the [general minor rule](https://github.com/eliottcassidy2000/math/blob/24c9cd701acfa5ad54de183bcd17aaf34a46df5b/research/euler-staircase-five-read-reciprocal-area.md). At six names, all 3A/2I subsets now enter the sum, but there is no sixth-degree coefficient. Simultaneous sign reversal lets us use 32 words rather than 64, and dividing their summed absolute scores by 64 gives the normalized TV slope. Outward interval arithmetic bounds this quantity uniformly on a whole box.

Split off the least still-allowed value of a currently open gap when a box does not yet certify slope below 1.3059; keep its unbounded remainder as a separate branch. The proof visits 1,296 boxes, closes 678 nonwinning leaves, and finds exactly two singleton leaves not below the threshold. Their gap words are (1,1,1,1,2) and its reversal with the matching active types. Both are the same winning layout under reflection. The search is exhaustive across the unbounded domain; 70 is only the largest value that the certificate needs to split off, not a limit on the placements allowed. This is a fixed-bank optimum at a common bulk location, not a feedback optimum or a statement about prime runs.

## Integer replay

```js

const T=10n**12n;
const flo=(x,y)=>x>=0n?x/y:-((-x+y-1n)/y), cei=(x,y)=>-flo(-x,y);
const plus=(a,b)=>[a[0]+b[0],a[1]+b[1]], neg=a=>[-a[1],-a[0]], sub=(a,b)=>plus(a,neg(b));
const min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y);
const mul=(a,b)=>{const q=a.flatMap(x=>b.map(y=>x*y));return [flo(min(q),T),cei(max(q),T)];};
const sq=a=>{const l=a[0]*a[0],u=a[1]*a[1];return [a[0]<=0n&&a[1]>=0n?0n:flo(min([l,u]),T),cei(max([l,u]),T)];};
const C=[40528n*T/100000n,40529n*T/100000n], threshold=13059n*T/10000n;
const hits=[],left=[];let n=0,closed=0,winner=0,best=0n,split=0;
function upper(g,A,B){
 const R={};for(const a of A)for(const b of B){let l=0,u=0;for(let k=Math.min(a,b);k<Math.max(a,b);k++){l+=g[k][0];u+=g[k][1];}const z=[u===Infinity?0n:flo(T,BigInt(u)),cei(T,BigInt(l))];R[a+','+b]=a>b?z:neg(z);}
 const b=(i,j)=>R[i+','+j], q=[];
 for(let i=0;i<A.length;i++)for(let k=i+1;k<A.length;k++)for(const j of B)
 q.push([[A[i],A[k],j],neg(mul(C,sq(sub(b(A[i],j),b(A[k],j)))))]);
 for(let aa=0;aa<A.length;aa++)for(let cc=aa+1;cc<A.length;cc++)for(let dd=cc+1;dd<A.length;dd++)for(let jj=0;jj<B.length;jj++)for(let ll=jj+1;ll<B.length;ll++){const [a,c,d]=[A[aa],A[cc],A[dd]],[j,l]=[B[jj],B[ll]];const D=sub(mul(sub(b(c,j),b(a,j)),sub(b(d,l),b(a,l))),mul(sub(b(d,j),b(a,j)),sub(b(c,l),b(a,l))));q.push([[a,c,d,j,l],mul(sq(C),sq(D))]);}
 let s=0n;for(let h=0;h<32;h++){const a=BigInt(A.reduce((x,i)=>x+(h>>i&1?-1:1),0))*T;let z=[a,a];for(const [w,v] of q){let e=1;for(const k of w)if(h>>k&1)e=-e;z=plus(z,e===1?v:neg(v));}s+=max([-z[0],z[1]]);}return cei(s,64n);
}
function close(g,A,B){
 n++;
 if(g.every(a=>a[0]===a[1])){const w={A,g:g.map(a=>a[0]),v:String(upper(g,A,B))};if(BigInt(w.v)>=threshold){winner++; hits.push(w); return;}}
 const y=upper(g,A,B);
 if(y<threshold){closed++;best=max([best,y]);return;}
 let i=-1;for(let j=0;j<5;j++)if(g[j][1]===Infinity&&(i<0||g[j][0]<g[i][0]))i=j;
 if(i<0||g[i][0]>101){left.push({g,A,y:String(y)});return;}
 const p=g[i][0];split=Math.max(split,p);const h=g.slice();h[i]=[p,p];close(h,A,B);h[i]=[p+2,Infinity];close(h,A,B);
}
for(let m=0;m<64;m++){const p=m&1, lo=Array.from({length:5},(_,i)=>(m>>(i+1)&1)?1:2);let a=p,A=[],B=[];for(let k=0;k<6;k++){(a%2?B:A).push(k);a+=lo[k]??0;}close(lo.map(x=>[x,Infinity]),A,B);}

console.log(n,closed,winner,split,String(best),String(T),JSON.stringify(hits),JSON.stringify(left.slice(0,10)),left.length);

if(left.length||n!==1296||closed!==678||winner!==2||split!==70||best!==1305888447512n)throw Error("counts");
const layouts=hits.map(h=>h.A.join(",")+":"+h.g.join(",")).sort().join(";");
if(layouts!=="0,1,3,5:2,1,1,1,1;0,2,4,5:1,1,1,1,2")throw Error("winning layouts");
```
