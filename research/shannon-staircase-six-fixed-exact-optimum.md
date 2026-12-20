# Exact six-fixed-read optimum for the staircase

The six-fixed maximum normalized TV slope is 5/8+(257/225)C+(896/675)C² = 1.3059594844, C=4/π². The unique maximizing layout up to lattice-preserving translation and reflection is active {0,2,4,6}, inactive {1,3}. It is *not* a consecutive interval. All other six-name layouts have slope at most 1.305888447512. With fewer sites, pad to a nonwinning six-name layout and project, so the same strict bound holds.

The [winning bank's exact leaf sum](https://github.com/eliottcassidy2000/math/blob/cd798e1719dcf2a7493c7c7aebfd078d2a5bb649/research/shannon-staircase-fixed-two-actives-budget-and-six-read-witness.md) exceeds 1.3059 even at the lower rational endpoint for C. The upper proof extends [Littlewood's fixed-five interval method](https://github.com/eliottcassidy2000/math/blob/80c38eec964b22292e5a631a509f5cc8b4a688e2/research/littlewood-staircase-five-fixed-exact-optimum.md) to all six-name parity patterns, with all 3A2I minors included. Each infinite box contains gaps of a prescribed parity; the reciprocal bounds contain all such real gaps as well, including the limit at infinity. The 678 closed nonwinning boxes are certified by outward-rounded arithmetic on all 32 sign words up to simultaneous reversal. Only two singleton boxes are excepted (the winner and its reflection). Largest split-off value 70 is a proof branching quantity, *not* an assumed geometric cutoff. The [six-read adaptive witness](https://github.com/eliottcassidy2000/math/blob/1c2f4940fc9ee145af78eea3880a39603f6f1f9e/research/shannon-staircase-six-read-quintic-reuse.md) therefore exceeds every six-read fixed bank by at least 0.5088818. No prime-run inference.

```js
const T=10n**12n;
const flo=(x,y)=>x>=0n?x/y:-((-x+y-1n)/y), cei=(x,y)=>-flo(-x,y);
const plus=(a,b)=>[a[0]+b[0],a[1]+b[1]], neg=a=>[-a[1],-a[0]], sub=(a,b)=>plus(a,neg(b));
const min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y);
const mul=(a,b)=>{const q=a.flatMap(x=>b.map(y=>x*y));return [flo(min(q),T),cei(max(q),T)];};
const sq=a=>{const l=a[0]*a[0],u=a[1]*a[1];return [a[0]<=0n&&a[1]>=0n?0n:flo(min([l,u]),T),cei(max([l,u]),T)];};
const C=[40528n*T/100000n,40529n*T/100000n], threshold=13059n*T/10000n;
let n=0,closed=0,winner=0,best=0n,split=0;
function upper(g,A,B){
 const R={};for(const a of A)for(const b of B){let l=0,u=0;for(let k=Math.min(a,b);k<Math.max(a,b);k++){l+=g[k][0];u+=g[k][1];}const z=[u===Infinity?0n:flo(T,BigInt(u)),cei(T,BigInt(l))];R[a+','+b]=a>b?z:neg(z);}
 const b=(i,j)=>R[i+','+j], q=[];
 for(let i=0;i<A.length;i++)for(let k=i+1;k<A.length;k++)for(const j of B)
 q.push([[A[i],A[k],j],neg(mul(C,sq(sub(b(A[i],j),b(A[k],j)))))]);
 for(let i=0;i<A.length;i++)for(let k=i+1;k<A.length;k++)for(let l=k+1;l<A.length;l++)for(let m=0;m<B.length;m++)for(let n=m+1;n<B.length;n++){const [a,c,d]=[A[i],A[k],A[l]],[j,e]=[B[m],B[n]];const D=sub(mul(sub(b(c,j),b(a,j)),sub(b(d,e),b(a,e))),mul(sub(b(d,j),b(a,j)),sub(b(c,e),b(a,e))));q.push([[a,c,d,j,e],mul(sq(C),sq(D))]);}
 let s=0n;for(let h=0;h<32;h++){const a=BigInt(A.reduce((x,i)=>x+(h>>i&1?-1:1),0))*T;let z=[a,a];for(const [w,v] of q){let e=1;for(const k of w)if(h>>k&1)e=-e;z=plus(z,e===1?v:neg(v));}s+=max([-z[0],z[1]]);}return cei(s,64n);
}
function close(g,A,B){
 n++;
 if(g.every(([l,u])=>l===u)&&((A.join()==="0,2,4,5"&&g.map(z=>z[0]).join()==="1,1,1,1,2")||(A.join()==="0,1,3,5"&&g.map(z=>z[0]).join()==="2,1,1,1,1"))){winner++;return;}
 const y=upper(g,A,B);
 if(y<threshold){closed++;best=max([best,y]);return;}
 let i=-1;for(let j=0;j<5;j++)if(g[j][1]===Infinity&&(i<0||g[j][0]<g[i][0]))i=j;
 if(i<0||g[i][0]>70)throw Error("unclosed "+JSON.stringify({g,A}));
 const p=g[i][0];split=Math.max(split,p);const h=g.slice();h[i]=[p,p];close(h,A,B);h[i]=[p+2,Infinity];close(h,A,B);
}
for(let m=0;m<64;m++){const p=m&1, lo=Array.from({length:5},(_,i)=>(m>>(i+1)&1)?1:2);let a=p,A=[],B=[];for(let k=0;k<6;k++){(a%2?B:A).push(k);a+=lo[k]??0;}close(lo.map(x=>[x,Infinity]),A,B);}
if(n!==1296 || closed!==678 || winner!==2 || split!==70 || best!==1305888447512n)throw Error("certificate");
const c=40528n;
if(5n*675n*100000n**2n+8n*771n*c*100000n+8n*896n*c*c <= 13059n*8n*675n*100000n**2n/10000n)throw Error("lower bound");
console.log(n,closed,winner,split,String(best));

```
