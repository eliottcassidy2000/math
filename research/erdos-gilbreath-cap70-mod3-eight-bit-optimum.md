# One small wheel turns the 14-bit Gilbreath cap-70 optimum into eight

The [shared-middle certificate](https://github.com/eliottcassidy2000/math/blob/faf1a04dbb48e93b578fdca79e9b0594149b66fc/research/erdos-gilbreath-shared-middle-cap70-fourteen-bit-certificate.md) proves a 14-digit optimum when unobserved gaps vary independently in each cap-70 exception patch. Admitting only prime endpoints nonzero modulo 3, with the phase furnished by the already named left endpoint of each exact spike, reduces the optimum to **eight**. The same eleven exact spike gaps, same indexed parity, same cap outside the spikes, and same 127,449 sparse prime-witness jumps are used. This is a finite cap at row six, not a universal argument for Gilbreath or a sharpness claim under the full prime language.

Every output cone testing a spike has seven half-gaps and eight endpoint residues. The central spike fixes the residues of its two endpoints. Give each of the other six endpoints either nonzero residue mod 3. Within a residue word the raw sets factor: for successive residues r,s keep half-gaps x with 2x ≡ s−r (mod 3), intersected with parity and the observed digits. This is an exact union of products for the mod-3 condition. It is a small case of the wheel-language and shared-boundary viewpoint, but it does not identify residues with actual primes. The previous two- and three-row upper bounds, with bisection only when needed, apply inside each product. The certificate checks 4,928 residue products and 8,482 boxes. Only two patches need bisection.

Index and surviving observations (offset/weight=value), with other patches needing none:
```
149687: -3/8=1
325850: 1/2=1
566212: -1/4=1
733586: -1/4=1 1/2=1
887311: 2/8=1
983013: -1/4=1 1/16=1
```

There are 16 explicit seven-gap witnesses in the lower replay. Each keeps the spike, the known parity and the mod-3 phase, yet exceeds 70 at depth six. The lower replay checks each witness can be extended to the full thirteen-gap patch for the bank it excludes. It propagates possible nonzero residues outward from the two fixed cone endpoints, using the supplied parity and any named digit outside the cone. For a one-bit patch only the empty bank needs exclusion; for a two-bit patch all 72 singleton banks are checked. Independence between disjoint patches then adds the minima; no exact endpoint sums, larger wheel, or unrequested prime facts are supplied.

## Replay

```js
const fold = x=>{for(let l=x.length-1;l;l--)for(let j=0;j<l;j++)x[j]=Math.abs(x[j]-x[j+1]);return x[0];};
function verify(P,bank,budget=25000, menus, index){
  const {a}=P;
  const D=a.map((x,i)=>i===6?[x]:Array.from({length:70},(_,j)=>j+1).filter(y=>!((x^y)&1)&&bank.every(([k,w,v])=>k!==i-6||!!(y&w)==!!v)));
  let nodes=0, witness;
  for(let i=index;i<=index;i++){
    const d=menus || D.slice(i,i+7), l=d.map(()=>0),r=d.map(x=>x.length-1);
    const rec=()=>{
      if(++nodes>budget)return -1;
      let prev=[],prev3=[];const L=d.map((x,k)=>x[l[k]]),R=d.map((x,k)=>x[r[k]]);
      if(fold(L.slice())>70){witness=L;return 0;}if(fold(R.slice())>70){witness=R;return 0;}
      for(let n=6;n;n--){
      const hi=[],hh=[];
      if(n>=3&&n%3===0) for(let k=0;k<n-2;k++){
        const dist=(b,x)=>{
          if(n!==6) return b<L[x]?L[x]-b:b>R[x]?b-R[x]:((b^L[x])&1);
          let i=l[x],j=r[x];const s=d[x];
          while(i<j){const m=(i+j)>>1;if(s[m]<b)i=m+1;else j=m;}
          return Math.min(Math.abs(s[i]-b),i>l[x]?Math.abs(s[i-1]-b):Infinity);
        };
        const ctr=x=>n===6?d[x].slice(l[x],r[x]+1):Array.from({length:1+((R[x]-L[x])>>1)},(_,i)=>L[x]+2*i);
        const max=(b,v,x)=>Math.max(Math.abs(dist(b,x)-v),Math.abs(Math.max(Math.abs(b-L[x]),Math.abs(b-R[x]))-v));
        const min=(b,v,x)=>Math.min(dist(b-v,x),dist(b+v,x));
        let h=0;
        for(const b of ctr(k+1))for(const c of ctr(k+2)){
          const v=Math.abs(b-c);
          h=Math.max(h,max(b,v,k)-min(c,v,k+3),max(c,v,k+3)-min(b,v,k));
        }
        hh[k]=h;
      }
      if(n>=2) for(let k=0;k<n-1;k++){
        const dist=(b,x)=>n===6 ? d[x].slice(l[x],r[x]+1).reduce((z,y)=>Math.min(z,Math.abs(b-y)),Infinity) : b<L[x]?L[x]-b:b>R[x]?b-R[x]:((b^L[x])&1);
        let h=0;
        for(const b of [L[k+1],R[k+1]]){
          h=Math.max(h, Math.max(Math.abs(b-L[k]),Math.abs(b-R[k]))-dist(b,k+2),Math.max(Math.abs(b-L[k+2]),Math.abs(b-R[k+2]))-dist(b,k));
        }
        hi[k]=h;
      }
      for(let k=0;k<n;k++){
        const p=(L[k]+L[k+1])&1;
        const v=Math.max(p,L[k]-R[k+1],L[k+1]-R[k]);
        R[k]=Math.max(R[k]-L[k+1],R[k+1]-L[k]);L[k]=v;
      }
      if(n<6)for(let k=0;k<n;k++)R[k]=Math.min(R[k],prev[k]);
      prev=hi; if(n%3===1)for(let k=0;k<n;k++)R[k]=Math.min(R[k],prev3[k]); if(n%3===0)prev3=hh;}

      if(R[0]<=70)return 1;
      let j=0; for(let k=1;k<7;k++)if(r[k]-l[k]>r[j]-l[j])j=k;
      if(l[j]===r[j])throw Error("inconsistent");
      const u=r[j],v=l[j],m=(u+v)>>1;
      r[j]=m; const left=rec();r[j]=u;if(left!==1)return left;
      l[j]=m+1; const right=rec();l[j]=v;return right;
    };
    const result=rec(); if(result!==1)return {result,nodes,cone:i,witness};
  }
  return {result:1,nodes};
}
function check(P,bank,budget=4000){
 let nodes=0,cases=0;
 for(let i=0;i<7;i++){
  const base=P.a.slice(i,i+7).map((x,t)=>i+t===6?[x]:Array.from({length:70},(_,j)=>j+1).filter(y=>!((x^y)&1)&&bank.every(([k,w,v])=>k!==i+t-6||!!(y&w)==!!v)));
  for(let mask=0;mask<64;mask++){
   let m=0;const R=Array.from({length:8},(_,j)=>i+j===6?P.anchor%3:i+j===7?(P.anchor+2*P.a[6])%3:1+((mask>>m++)&1));
   const D=base.map((d,j)=>d.filter(x=>(R[j]+2*x)%3===R[j+1]));
   if(D.some(x=>!x.length))continue;
   cases++;const r=verify(P,bank,budget,D,i);nodes+=r.nodes;
   if(r.result!==1)return {...r,R,cases,total:nodes};
  }
 }
 return {result:1,cases,total:nodes};
}
const n=16290089, C=new Uint8Array(n+1), p=[];
for(let a=2;a*a<=n;a++)if(!C[a])for(let b=a*a;b<=n;b+=a)C[b]=1;
for(let a=3;a<=n;a+=2)if(!C[a])p.push(a);
const g=p.slice(1).map((x,i)=>(x-p[i])/2);
const I=g.flatMap((x,i)=>x>70?[i]:[]);
const B=[[[-3,8,1]],[[1,2,1]],[],[],[[-1,4,1]],[],[[-1,4,1],[1,2,1]],[],[[2,8,1]],[],[[-1,4,1],[1,16,1]]];
const A=[2010733,4652353,6034247,7230331,8421251,10343761,11113933,11981443,13626257,14246971,15203977];
const W={"149687":[[2,[3,5,3,1,74,1,3]]],"325850":[[6,[77,1,2,4,3,6,6]]],"566212":[[0,[4,3,3,3,2,3,76]]],"733586":[[0,[6,3,5,4,3,3,77]],[0,[2,7,5,4,3,3,77]],[0,[18,9,5,6,3,1,77]],[0,[8,19,11,6,3,1,77]],[6,[77,1,2,4,3,6,6]]],"887311":[[4,[3,3,75,3,3,3,3]]],"983013":[[0,[9,6,2,4,3,3,77]],[0,[15,6,2,4,3,3,77]],[0,[3,6,2,4,3,3,77]],[0,[3,2,6,4,3,3,77]],[0,[3,8,6,4,3,3,77]],[0,[3,2,4,2,3,1,77]],[6,[77,1,3,5,4,3,6]]]};
const J=[149687,325850,415067,491235,566212,685901,733586,786920,887311,925060,983013];
if(g.length!==1048576||I.join(",")!==J.join(","))throw Error("panel");
let cases=0,nodes=0,nw=0,excluded=0;
for(const [k,i] of I.entries()){
 const P={a:g.slice(i-6,i+7),anchor:p[i]}, b=B[k];
 if(A[k]!==P.anchor||b.some(([o,d,z])=>+!!(P.a[o+6]&d)!==z))throw Error("input");
 const r=check(P,b,20000);
 if(r.result!==1)throw Error("unproved");
 cases+=r.cases;nodes+=r.total;
 if(b.length===0)continue;
 let ws=W[i];nw+=ws.length;
 for(const [j,y] of ws){
   if(y.length!==7||y.some((x,t)=>x<=0||((x^P.a[j+t])&1)||(j+t===6?x!==P.a[6]:x>70))
     ||fold(y.slice())<=70)throw Error("bad witness");
   let x=P.anchor-2*y.slice(0,6-j).reduce((s,t)=>s+t,0);
   if(x%3===0)throw Error("wheel");
   for(const h of y){x+=2*h;if(x%3===0)throw Error("wheel");}
 }
 const pool=b.length===1?[[]]:P.a.flatMap((x,j)=>j===6?[]:[2,4,8,16,32,64].map(d=>[[j-6,d,+!!(x&d)]]));
 for(const bank of pool){
   if(!ws.some(([j,y])=>{
     const start=P.anchor-2*y.slice(0,6-j).reduce((s,t)=>s+t,0);
     const stop=start+2*y.reduce((s,t)=>s+t,0);
     for(const [end,sign] of [[j,-1],[j+7,1]]){
       let R=[((sign===1?stop:start)%3+3)%3];
       for(let t=end+(sign===-1?-1:0);t>=0&&t<13;t+=sign){
         const V=[];
         for(let x=1;x<=70;x++)if(!((x^P.a[t])&1)&&bank.every(([o,d,z])=>o+6!==t||+!!(x&d)===z))
           for(const r of R){const q=(r+sign*2*x+150)%3;if(q&&!V.includes(q))V.push(q);}
         R=V;if(!R.length)return false;
       }
     }
     return bank.every(([o,d,z])=>{const t=o+6-j;return t<0||t>6||+!!(y[t]&d)===z;});
   }))throw Error("lower bound");
   excluded++;
 }
}
if(B.flat().length!==8||cases!==4928||nodes!==8482||nw!==16||excluded!==148)throw Error("totals");
console.log({cases,nodes,nw,excluded});
```
