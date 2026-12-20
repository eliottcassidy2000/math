# The period-720 lift misses both third obstinate targets

The [period-480 exact deficit](https://github.com/eliottcassidy2000/math/blob/40a2fbeac39f921b53149057c35caeaf404201ec/research/nemenyi-obstinate-third-target-period480-exact-deficits.md) and [period-720 capacity scan](https://github.com/eliottcassidy2000/math/blob/8caf93d0a3c6eeb1ecfe72bc108e70f7138579b8/research/gauss-obstinate-third-target-period720-coupled-capacity.md) keep the original independently shifted gap-two pair fixed. In that same fixture, allowing both unused old guards and **every new period-720 prime**, there are at least **3** uncovered phases at N−2 and at least **14** at N+4. These are lower bounds, not claimed exact optima. There is no general exclusion of obstinate triples.

The [Cunningham/Mersenne table, row 720](https://devalco.de/mersenne_factor.html#L960) gives 18 new primes. The replay verifies the published factor product and derives their doubling orders by modular iteration. It does not factor a new integer. The new orders with multiplicity are 9,18,36,36,45,45,72,72,90,144,144,180,180,180,360,360,720,720.

### Weighted and marked supply

A residual old hole h has three lifts. Since lcm(d,240)=720 for every new order d, each new guard (a residue modulo d) hits at most one copy of each old hole, and hits only holes in one residue modulo gcd(d,240)=d/3. With nonnegative integer weights W(h), any weighted cover has demand 3ΣW(h) and supply at most the sum, over new guards, of their maximum residue-class weight. Thus a positive difference Δ leaves at least ceil(Δ/max W) phases uncovered. This inference is exact; the floating-point LP below is only used to *propose* integer weights, which are then checked with exact integer arithmetic.

The fastest pruner already keeps all residual locations after selecting both old spares and uses three group weights on h mod 3. A four-guard block has a sharper joint bound: orders 9,18,36,36 occupy a mod-9 row, a half-row and two quarters. A 12-state knapsack distributes these over the nine rows, counting overlap only once. Larger guards may then be bounded independently. This gives the clean fourteen-hole bound at N+4. At N−2 the cheap passes leave just **353 distinct residual hole boards** not yet proved to have three holes. For each, a separate nonnegative weight vector certifies at least three. No case is discarded because a numerical solver claims infeasibility.

The two old spare classes are nested if they intersect (their orders are 40 and 80 or 240). One can move the narrower class to any disjoint phase without losing previously covered cells. Therefore disjoint pairs suffice for a universal lower bound. The scan includes all 69,120 labelled old-template/origin choices and only deduplicates when the residual 240-mask and spare order agree.

## Standalone JavaScript replay

```js
const FIXTURE=(()=>{

const old=[[3,2,0,1],[7,3,null,1],[5,4,1,3],[31,5,null,2],[17,8,3,7],[11,10,5,0],[13,12,8,2],[151,15,null,9],[41,20,18,8],[241,24,7,19],[331,30,21,6],[61681,40,7,27],[61,60,26,56],[1321,60,14,44],[4562284561,120,78,18]],N=240;
const p=[257,97,673,4278255361,394783681,46908728641],D=[16,48,48,80,240,240];

const mod=(a,p)=>(a%p+p)%p;
function p2(n,p){let z=1n,a=2n,b=BigInt(n),m=BigInt(p);for(;b;b>>=1n,a=a*a%m)if(b&1n)z=z*a%m;return Number(z);}
const templates=[];
for(const [r16,A,B] of [[7,15,47],[15,23,39]])for(const [u,v] of [[A,B],[B,A]])for(let i=3;i<6;i++)for(let j=3;j<6;j++)if(i!==j){
 let row=old.filter(q=>q[0]!==61681).concat([[p[0],D[0],r16,(r16+8)%16],[p[1],D[1],u,(u+24)%48],[p[2],D[2],v,(v+24)%48],
 [p[i],D[i],(78+D[i]/2)%D[i],78%D[i]],[p[j],D[j],(198+D[j]/2)%D[j],198%D[j]]]);
 const rails=[];
 for(let s=0;s<2;s++){
  const ex=new Set();
  for(let e=0;e<240;e++){let h=row.filter(x=>e%x[1]===x[2+s]);if(h.length===1)ex.add(h[0]);}
  const Q=[...ex].map(a=>[a[0],a[1],a[2+s]]);
  if(Q.length!==[7,13][s]||!Array.from({length:240},(_,i)=>i).every(e=>Q.some(([,d,r])=>e%d===r)))throw Error("rail");
  rails.push(Q);

 }
 templates.push(rails);
}
return templates;
})();
const all=["3","3","3","5","5","7","11","13","17","19","31","37","41","61","73","97","109","151","181","241","257","331","433","577","631","673","1321","23311","38737","54001","61681","8369281","18837001","29247661","394783681","4278255361","4562284561","46908728641","168692292721","487824887233","469775495062434961","750016890283777055704738227247474485366338380663681"].map(BigInt);
if(all.reduce((a,b)=>a*b,1n)!==(1n<<720n)-1n)throw Error("factor product");
const INV=[...new Set(all)].flatMap(p=>{let r=2n%p,d=1;while(r!==1n&&d<=720){r=2n*r%p;d++;}if(d>720)throw Error("order");return 240%d?[[String(p),d,720/d]]:[];});
const left=(()=>{

const used=FIXTURE, ds=INV.map(z=>z[1]), primePool=[4278255361,394783681,46908728641];
const gcd=(a,b)=>b?gcd(b,a%b):a,mods=[...new Set(ds.map(d=>gcd(d,240)))];
const mod=(x,p)=>(x%p+p)%p;
function scan(t){
 let best=3,path=null,seen=new Map(),over=0,count=0,tested=0,hard=new Map();
 function ceil(H,D){let c=new Uint8Array(40),b=new Uint8Array(D);
   for(const e of H){c[e%40]++;b[e%D]++;}
   const R=Array.from({length:40},(_,i)=>i).sort((u,v)=>c[v]-c[u]);
   let e=0,rv=0,jv=0;
   for(let j=0;j<D;j++){const r=R[j%40===R[0]?1:0],z=c[r]+b[j];if(z>e){e=z;rv=r;jv=j;}}
   return {n:H.length-e,c,b,rv,jv};
 }
 const bc=new Map();
 function broad(H,W=[1,1,1]){
  const C=new Uint8Array(12);for(const h of H)C[h%12]+=W[h%3];const key=C.join();if(bc.has(key))return bc.get(key);
  let A=new Int16Array(12).fill(-1);A[0]=0;
  const counts=Array.from({length:12},(_,i)=>[i>>0?Math.floor(i/6):0,Math.floor(i/3)%2,i%3]);
  for(let j=0;j<9;j++){
    const R=Array.from({length:4},(_,i)=>C[(j%3+3*i)%12]),tot=R.reduce((a,b)=>a+b,0),C2=A.slice();
    const opts=[[6,tot]];
    for(let b=0;b<=1;b++)for(let c=0;c<=2;c++){
       let mx=0;
       for(let x of (b?[5,10]:[0]))for(let y=0;y<16;y++)if((y&x)===0&&((y&1)+((y>>1)&1)+((y>>2)&1)+((y>>3)&1)===c)){
          let k=0;for(let t=0;t<4;t++)if((x|y)>>t&1)k+=R[t];mx=Math.max(mx,k);}
       opts.push([3*b+c,mx]);
    }
    for(let i=0;i<12;i++)if(A[i]>=0)for(const [k,v] of opts)if(counts[i].every((z,p)=>z+counts[k][p]<=[1,1,2][p]))C2[i+k]=Math.max(C2[i+k],A[i]+v);
    A=C2;
  }
  const val=Math.max(...A);bc.set(key,val);return val;
 }
 function cap(H){const M=mods.map(m=>{const R=new Uint8Array(m);for(const h of H)R[h%m]++;return Math.max(...R);});return ds.filter(d=>d!==9&&d!==18&&d!==36).reduce((v,d)=>v+M[mods.indexOf(gcd(d,240))],0)+broad(H);}
 for(const [ti,rails] of used.entries()){
  const [A,B]=rails,D=B.some(([p])=>p===4278255361)?240:80;
  const R=[B,A].map((Q,i)=>Array.from({length:i?48:240},(_,v)=>{
    let x=0n;
    for(const [p,d,r] of Q){let b=1;for(let k=0;k<(r+v)%d;k++)b=2*b%p;const K=mod(b+t-2*i,p);
      for(let e=0,a=1;e<d;e++,a=a*2%p)if(a===K){for(let f=e;f<240;f+=d)x|=1n<<BigInt(f);break;}
    }return x;
  }));
  for(let x=0;x<240;x+=2)for(let y=0;y<48;y+=2){
   count++;const Q=R[0][x]|R[1][y],id=D+":"+Q;
   if(seen.has(id))continue;
   const H=Array.from({length:240},(_,n)=>n).filter(n=>!(Q>>BigInt(n)&1n)),e=ceil(H,D),cc=cap(H);
   const coarse=3*e.n-cc;seen.set(id,coarse);
   if(coarse>=best)continue;
   for(let a=0;a<40;a++)for(let b=0;b<D;b++){
    if(b%40===a || 3*(H.length-e.c[a]-e.b[b])-cc>=best)continue;
    const T=H.filter(z=>z%40!==a&&z%D!==b),cv=cap(T);let v=3*T.length-cv;tested++;
    if(v<best){
     const freq=[0,0,0];for(const z of T)freq[z%3]++;
     const G=ds.map(d=>{const m=gcd(d,240),a=new Uint8Array(m),b=[0,0,0];for(const z of T)a[z%m]++;for(let j=0;j<m;j++)b[j%3]=Math.max(b[j%3],a[j]);return b;});
     for(let a=0;a<=4;a++)for(let b=0;b<=4;b++)for(let c=0;c<=4;c++){
       const W=Math.max(a,b,c);if(!W)continue;
       const demand=3*(a*freq[0]+b*freq[1]+c*freq[2]);const supply=G.reduce((z,[x,y,w])=>z+Math.max(a*x,b*y,c*w),0);
       v=Math.max(v,Math.ceil((demand-supply)/W));if(v>=best)break; 
     }
    }
    if(v<best){
      const freq=[0,0,0];for(const z of T)freq[z%3]++;
      const G=ds.map(d=>{const m=gcd(d,240),A=new Uint8Array(m),B=[0,0,0];for(const z of T)A[z%m]++;for(let j=0;j<m;j++)B[j%3]=Math.max(B[j%3],A[j]);return B;}).filter((_,i)=>![9,18,36].includes(ds[i]));
      weights:for(let a=0;a<=4;a++)for(let b=0;b<=4;b++)for(let c=0;c<=4;c++){
        const W=Math.max(a,b,c);if(!W)continue;
        const demand=3*(a*freq[0]+b*freq[1]+c*freq[2]);
        const supply=broad(T,[a,b,c])+G.reduce((z,[x,y,w])=>z+Math.max(a*x,b*y,c*w),0);
        v=Math.max(v,Math.ceil((demand-supply)/W));if(v>=best)break weights;
      }
    }
    if(v<best){hard.set(T.join(),{t,ti,x,y,D,a,b,value:v,H:T});}
   }
  }
 }
 return {t,best,path,count,unique:seen.size,tested,hard:[...hard.values()]};
}
return scan(-2);
})();
const right=(()=>{

const used=FIXTURE, ds=INV.map(z=>z[1]), primePool=[4278255361,394783681,46908728641];
const gcd=(a,b)=>b?gcd(b,a%b):a,mods=[...new Set(ds.map(d=>gcd(d,240)))];
const mod=(x,p)=>(x%p+p)%p;
function scan(t){
 let best=721,path=null,seen=new Map(),over=0,count=0,tested=0;
 function ceil(H,D){let c=new Uint8Array(40),b=new Uint8Array(D);
   for(const e of H){c[e%40]++;b[e%D]++;}
   const R=Array.from({length:40},(_,i)=>i).sort((u,v)=>c[v]-c[u]);
   let e=0,rv=0,jv=0;
   for(let j=0;j<D;j++){const r=R[j%40===R[0]?1:0],z=c[r]+b[j];if(z>e){e=z;rv=r;jv=j;}}
   return {n:H.length-e,c,b,rv,jv};
 }
 function broad(H){
  const C=new Uint8Array(12);for(const h of H)C[h%12]++;
  let A=new Int16Array(12).fill(-1);A[0]=0;
  const counts=Array.from({length:12},(_,i)=>[i>>0?Math.floor(i/6):0,Math.floor(i/3)%2,i%3]);
  for(let j=0;j<9;j++){
    const R=Array.from({length:4},(_,i)=>C[(j%3+3*i)%12]),tot=R.reduce((a,b)=>a+b,0),C2=A.slice();
    const opts=[[6,tot]];
    for(let b=0;b<=1;b++)for(let c=0;c<=2;c++){
       let mx=0;
       for(let x of (b?[5,10]:[0]))for(let y=0;y<16;y++)if((y&x)===0&&((y&1)+((y>>1)&1)+((y>>2)&1)+((y>>3)&1)===c)){
          let k=0;for(let t=0;t<4;t++)if((x|y)>>t&1)k+=R[t];mx=Math.max(mx,k);}
       opts.push([3*b+c,mx]);
    }
    for(let i=0;i<12;i++)if(A[i]>=0)for(const [k,v] of opts)if(counts[i].every((z,p)=>z+counts[k][p]<=[1,1,2][p]))C2[i+k]=Math.max(C2[i+k],A[i]+v);
    A=C2;
  }
  return Math.max(...A);
 }
 function cap(H){const M=mods.map(m=>{const R=new Uint8Array(m);for(const h of H)R[h%m]++;return Math.max(...R);});return ds.filter(d=>d!==9&&d!==18&&d!==36).reduce((v,d)=>v+M[mods.indexOf(gcd(d,240))],0)+broad(H);}
 for(const [ti,rails] of used.entries()){
  const [A,B]=rails,D=B.some(([p])=>p===4278255361)?240:80;
  const R=[B,A].map((Q,i)=>Array.from({length:i?48:240},(_,v)=>{
    let x=0n;
    for(const [p,d,r] of Q){let b=1;for(let k=0;k<(r+v)%d;k++)b=2*b%p;const K=mod(b+t-2*i,p);
      for(let e=0,a=1;e<d;e++,a=a*2%p)if(a===K){for(let f=e;f<240;f+=d)x|=1n<<BigInt(f);break;}
    }return x;
  }));
  for(let x=0;x<240;x+=2)for(let y=0;y<48;y+=2){
   count++;const Q=R[0][x]|R[1][y],id=D+":"+Q;
   if(seen.has(id))continue;
   const H=Array.from({length:240},(_,n)=>n).filter(n=>!(Q>>BigInt(n)&1n)),e=ceil(H,D),cc=cap(H);
   const coarse=3*e.n-cc;seen.set(id,coarse);
   if(coarse>=best)continue;
   for(let a=0;a<40;a++)for(let b=0;b<D;b++){
    if(b%40===a || 3*(H.length-e.c[a]-e.b[b])-cc>=best)continue;
    const T=H.filter(z=>z%40!==a&&z%D!==b),cv=cap(T);let v=3*T.length-cv;tested++;
    if(v<best){
     const freq=[0,0,0];for(const z of T)freq[z%3]++;
     const G=ds.map(d=>{const m=gcd(d,240),a=new Uint8Array(m),b=[0,0,0];for(const z of T)a[z%m]++;for(let j=0;j<m;j++)b[j%3]=Math.max(b[j%3],a[j]);return b;});
     for(let a=0;a<=4;a++)for(let b=0;b<=4;b++)for(let c=0;c<=4;c++){
       const W=Math.max(a,b,c);if(!W)continue;
       const demand=3*(a*freq[0]+b*freq[1]+c*freq[2]);const supply=G.reduce((z,[x,y,w])=>z+Math.max(a*x,b*y,c*w),0);
       v=Math.max(v,Math.ceil((demand-supply)/W)); 
     }
    }
    if(v<best){best=v;path={t,ti,x,y,D,a,b,best,raw:H.length,n:T.length,cap:cv,H:T};}
   }
  }
 }
 return {t,best,path,count,unique:seen.size,tested};
}
return scan(4);
})();
if(left.count!==69120||right.count!==69120||left.hard.length!==353||right.best!==14)throw Error("scan");
const ws=((H,D)=>{

function simplex(A,b,c){
 const m=b.length,n=c.length,N=n+1;const t=Array.from({length:m+1},(_,i)=>Float64Array.from(i<m?[...A[i],b[i]]:[...c.map(x=>-x),0]));
 const B=Array.from({length:m},(_,i)=>n+i),C=Array.from({length:n},(_,i)=>i);
 for(let z=0;z<20000;z++){
  let s=-1;for(let j=0;j<n;j++)if(t[m][j]<-1e-9&&(s<0||C[j]<C[s]))s=j;
  if(s<0){const X=Array(n).fill(0);for(let i=0;i<m;i++)if(B[i]<n)X[B[i]]=t[i][n];return X;}
  let r=-1;
  for(let i=0;i<m;i++)if(t[i][s]>1e-9&&(r<0||t[i][n]/t[i][s]<t[r][n]/t[r][s]-1e-9||Math.abs(t[i][n]/t[i][s]-t[r][n]/t[r][s])<=1e-9&&B[i]<B[r]))r=i;
  if(r<0)throw Error("unbounded");
  const p=t[r][s];for(let j=0;j<N;j++)if(j!==s)t[r][j]/=p;
  for(let i=0;i<=m;i++)if(i!==r){const f=t[i][s];if(Math.abs(f)<1e-13)continue;for(let j=0;j<N;j++)if(j!==s)t[i][j]-=f*t[r][j];t[i][s]=-f/p;}
  t[r][s]=1/p;[B[r],C[s]]=[C[s],B[r]];
 }
 throw Error("timeout");
}
const groups=[...new Set(D.map(z=>z[1]/3))].map(m=>[m,D.filter(z=>z[1]/3===m).length]);
const res=[];
for(const h of H){
 const n=h.H.length,m=groups.length,N=n+m,A=[],b=[],c=Array(N).fill(3);
 for(let i=0;i<n;i++){const a=Array(N).fill(0);a[i]=1;A.push(a);b.push(1);}
 for(let j=0;j<m;j++){
  const [d,mult]=groups[j];c[n+j]=-mult;
  const C=new Map;for(let i=0;i<n;i++){const r=h.H[i]%d;const a=C.get(r)??Array(N).fill(0);a[i]=1;C.set(r,a);}
  for(const a of C.values()){a[n+j]=-1;A.push(a);b.push(0);}
 }
 const X=simplex(A,b,c),W=X.slice(0,n).map(x=>Math.max(0,Math.round(x*12000000))),v=3*W.reduce((a,b)=>a+b,0);
 const cap=groups.reduce((sum,[d,k])=>{const A=new Float64Array(d);for(let i=0;i<n;i++)A[h.H[i]%d]+=W[i];return sum+k*Math.max(...A);},0);
 res.push({H:h.H,W,v:v-cap});
}
return res;
})(left.hard,INV);
const deficits=ws.map(x=>Math.ceil(x.v/Math.max(1,...x.W)));
if(deficits.length!==353||Math.min(...deficits)<3)throw Error("integral certificate");
console.log({left:3,right:right.best,hard:ws.length,checked:left.count});
```
