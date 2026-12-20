# Let the worst loss mix choose the next cap ledger

[Gauss's seven-selector bank](https://github.com/eliottcassidy2000/math/blob/ca527fb3fdf3c9487347f491bc734a007f686486/research/gauss-gilbreath-mixed-endpoint-loss-ledgers-depth-fourteen.md) uses two potentially different linear upper reads on one common loss simplex. An adversarially chosen selector and a rational weighted *combination* of several upper reads lower the depth-12 to depth-14 balanced factors:
```
depth         old bound (approximate)          new certified bound
 12                   28.15                           26.93
 13                   44.96                           43.51
 14                   71.77                           70.96
```
These are synthetic real-cone upper bounds, not sharpness or prime-wall claims.

## Find a lower selector at the current bottleneck

For fixed turns normalize the nonnegative losses by the total deficit. This is one named simplex. Every run of the [upper/lower rule](https://github.com/eliottcassidy2000/math/blob/f75903a9f0dd502d29c94b5e3cd5ec22a5d37c31/research/gilbreath-two-sided-loss-ledgers-depth-thirteen.md) yields two valid vectors f, each bounding its endpoint by f·loss. Thus any convex combination of the *whole* vectors (from either side) bounds the smaller endpoint. If a weighted combination has each coordinate ≤K, it certifies K on the simplex. The key is to find new valid vectors without guessing another global score. The current matrix game supplies a worst candidate loss mixture x; at each outward update choose the lower form with largest dot product against x. This is still one of the valid lower forms, in every coordinate jointly. Each resulting run supplies two more cuts valid for every actual loss vector, not just for the guiding x.

The game calculation is used only to **suggest** mixture weights and selectors. You can shift the form entries by a positive constant and solve the resulting positive covering game (maximize the total weight subject to the shifted weighted coordinates being at most one). Its dual gives the next guiding loss vector. No correctness of floating-point optimization is required: round the proposed weights to nonnegative integers and certify every coordinate of their weighted sum by integer comparison. The initial check that skips paths uses only exact pair-segment cross products. At the three stated thresholds only two paths per depth need the enlarged bank.

## Replay

Use Node or any modern JavaScript runtime. The damping threshold T is 36, 40 or 80 respectively as in Gauss's calculation. For δ≥M/T the trivial endpoint bound is at most T/2, already below each claimed limit. The integers for the final comparison are within the exact-integer range of JavaScript. Floating-point operations inside the pivoting and selector score only choose candidates.

```js
const C=(n,k)=>{if(k<0||n<k)return 0;let v=1;for(let i=1;i<=k;i++)v=v*(n-i+1)/i;return Math.round(v)};
const K=(n,i)=>n===0?1:C(Math.max(i,n-i)-1,Math.floor((Math.max(i,n-i)-1)/2));
const add=(a,b)=>a.map((x,i)=>x+b[i]),sub=(a,b)=>a.map((x,i)=>x-b[i]),max=a=>Math.max(...a),sum=a=>a.reduce((s,x)=>s+x,0); 
function yieldPairs(w,T,mode){let n=w.length,zero=Array(n+1).fill(0),U=[zero],L=[zero],bit=[1],p=0;
function best(ls){let b=ls[0]; const score=a=>typeof mode==='function'?mode(a):mode==1?sum(a):mode==2?sum(a)+max(a)*2:mode==3?sum(a.map(x=>x*Math.abs(x))):mode==4?sum(a.slice(4)):mode==5?sum(a.map((x,i)=>x*(i+1))):mode==6?sum(a.map((x,i)=>x*(i+1)**2)):mode==7?max(a)+.05*sum(a):mode==8?Math.min(...a):mode==9?sum(a.map((x,i)=>x*(a.length-i))):mode==10?sum(a.map(x=>x**3)):mode==11?max(a):0;for(let a of ls.slice(1))if(score(a)>score(b))b=a;return b;}
for(let k=0;k<n;k++){let m=p+w[k],s=2*p+1-m,bita=Array(k+2).fill(-1),up=Array(k+2).fill(zero),lw=Array(k+2).fill(zero);up[m]=lw[m]=zero.map((_,r)=>+(r>k));up[s]=lw[s]=zero.map((_,r)=>+(r===k));bita[m]=1;bita[s]=0;
const go=(i,j,h)=>{up[i]=add(up[j],U[h]);lw[i]=best([zero,sub(lw[j],U[h]),sub(L[h],up[j])]);if(bit[h]===1){up[i]=sub(U[h],lw[j]);lw[i]=best([zero,sub(L[h],up[j])]);if(bita[j]>=0)bita[i]=1-bita[j];}else if(bit[h]===0&&bita[j]>=0&&(max(add(add(up[i],up[j]),U[h]))<=T||Math.min(max(up[i]),K(k+1,i))+Math.min(max(up[j]),K(k+1,j))+Math.min(max(U[h]),K(k,h))<=T))bita[i]=bita[j];};
for(let i=p-1;i>=0;i--)go(i,i+1,i);for(let i=p+2;i<k+2;i++)go(i,i-1,i-1);U=up;L=lw;bit=bita;p=m;}
return U[0].map((x,i)=>[x,U[n][i]]);}
function dual(forms){
 let n=forms.length,m=forms[0].length,S=1-Math.min(0,...forms.flat()); let bas=Array.from({length:m},(_,i)=>n+i);
 let a=forms[0].map((_,i)=>[...forms.map(r=>r[i]+S),...forms[0].map((_,j)=>+(i===j)),1]);a.push([...forms.map(()=>-1),...forms[0].map(()=>0),0]);
 while(true){let j=a[m].findIndex((x,i)=>i<n+m&&x< -1e-10);if(j<0)break;let k=-1,best=Infinity;for(let i=0;i<m;i++)if(a[i][j]>1e-10){let x=a[i].at(-1)/a[i][j];if(x<best-1e-10){best=x;k=i}}if(k<0)throw Error("unbounded");bas[k]=j;let d=a[k][j];a[k]=a[k].map(x=>x/d);for(let i=0;i<=m;i++)if(i!==k){let x=a[i][j];if(x!==0)a[i]=a[i].map((v,z)=>v-x*a[k][z]);}}
 let u=Array(n).fill(0);for(let j=0;j<m;j++)if(bas[j]<n)u[bas[j]]=a[j].at(-1);let q=u.reduce((x,y)=>x+y,0);let p=u.map(x=>Math.max(0,Math.round(1000000*x/q))),den=p.reduce((x,y)=>x+y,0);let num=Math.max(...forms[0].map((_,j)=>forms.reduce((tot,f,i)=>tot+p[i]*f[j],0)));const X=a[m].slice(n,n+m), Q=X.reduce((a,b)=>a+b,0);return [num/den,num,den,p,X.map(x=>x/Q)];
}
function verify(n,T,K100){
 const modes=[3,1,11,8,5,9,10];
 let count=0, top=0;
 for(let j=0;j<2**(n-1);j++){
   const w=[..."0"+j.toString(2).padStart(n-1,"0")].map(Number),V=yieldPairs(w,T,3);
   let pass=true;
   for(const [x,y] of V){
     if(100*Math.min(x,y)>K100)pass=false;
     for(const [z,v] of V)if((x-y)*(z-v)<0){
       let P=x*(v-z)+z*(x-y),Q=x-y-z+v;
       if(Q<0){P=-P;Q=-Q}
       if(100*P>K100*Q)pass=false;
     }
   }
   if(pass)continue;
   count++;
   const forms=modes.flatMap(m=>{const P=yieldPairs(w,T,m);return [P.map(r=>r[0]),P.map(r=>r[1])]});
   let [val,num,den,p,X]=dual(forms);
   for(let k=0;k<20&&100*num>K100*den;k++){
      const P=yieldPairs(w,T,a=>a.reduce((s,v,i)=>s+v*X[i],0));
      const ff=[P.map(r=>r[0]),P.map(r=>r[1])].filter(a=>!forms.some(f=>f.join()==a.join()));
      if(!ff.length)break;
      forms.push(...ff);[val,num,den,p,X]=dual(forms);
   }
   if(!Number.isSafeInteger(num)||!Number.isSafeInteger(den)||den<=0||
       p.some(x=>!Number.isSafeInteger(x)||x<0)||100*num>K100*den)
       throw Error("certificate failed on "+w);
   top=Math.max(top,num/den);
 }
 if(T*50>K100)throw Error("large deficit");
 return [n,count,top];
}
for (const p of [[12,36,2693],[13,40,4351],[14,80,7096]]) {
  console.log(verify(...p)); // [depth, 2, largest checked mixture bound]
}
```

Archive transfers: the [common-loss cap test](https://github.com/eliottcassidy2000/math/blob/f0f5ba20b5579a87851ca33b3708c185ceb2d8f6/research/euler-gilbreath-path-adaptive-cap-bit-bounds-depth-thirteen.md) keeps all comparison sites in one simplex; the [K4 historical-flip receipt](https://github.com/eliottcassidy2000/math/blob/9a92a3ae3e8550a54968a29caec138ffae43e6e6/research/gilbreath-historical-sign-flip-lucas-receipt.md) keeps every sign attached to its actual comparison; the [rooted atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) separates choosing reports from certifying their combined information.
