(function verify(log) {
  "use strict";
  const ck=(x,s)=>{if(!x)throw Error(s)}, S=10n**75n;
  const floor=(x,y)=>{ck(y>0n,"bad denominator");let a=x/y;return x<0n&&x%y?a-1n:a;}, ceil=(x,y)=>-floor(-x,y);
  const R=(x,y=1)=>[floor(BigInt(x)*S,BigInt(y)),ceil(BigInt(x)*S,BigInt(y))],Z=R(0),O=R(1);
  const add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b));
  const mul=(a,b)=>{let t=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return[floor(t.reduce((a,b)=>a<b?a:b),S),ceil(t.reduce((a,b)=>a>b?a:b),S)];};
  const inv=a=>{ck(a[0]>0n,"positive divisor interval");return[floor(S*S,a[1]),ceil(S*S,a[0])];},div=(a,b)=>mul(a,inv(b));
  const above=(a,b)=>a[0]>b[1];
  function ln(p,q=1){
    const z=R(p-q,p+q),z2=mul(z,z);let pow=z,total=Z;
    for(let j=0;j<560;j++){total=add(total,mul(pow,R(1,2*j+1)));pow=mul(pow,z2);}
    let v=mul(R(2),total),tail=mul(R(2,1121),div(pow,sub(O,z2)));
    return [v[0],v[1]+tail[1]];
  }
  function exminus(x) {
    const v=mul(x,R(1,128));ck(v[0]>=0n&&v[1]<=S/2n,"exp range");
    let t=O,sum=O;for(let k=1;k<=40;k++){t=mul(t,mul(v,R(1,k)));sum=add(sum,t);}
    let tail=mul(t,mul(v,R(2,41)));sum=[sum[0],sum[1]+tail[1]];
    let a=inv(sum);for(let k=0;k<7;k++)a=mul(a,a);
    return a;
  }
  const ln2=ln(2),ln3=ln(3),u=ln(7),v13=ln(13),L=ln(19),d=sub(L,u),shift=sub(v13,u),edge=sub(L,v13);
  let gh=Z;for(let i=1;i<=1000;i++)gh=add(gh,R(1,i));
  ck(above(R(57772,100000),sub(gh,mul(R(3),ln(10)))),"Euler constant bracket");
  const sqrtLo=2645751n,sqrtHi=2645752n;
  ck(sqrtLo**2n<7n*10n**12n&&sqrtHi**2n>7n*10n**12n,"sqrt7 bracket");
  const c=div(u,[R(sqrtLo,1000000)[0],R(sqrtHi,1000000)[1]]); const r13=3605551n, s13=3605552n; ck(r13*r13<13n*10n**12n&&s13*s13>13n*10n**12n,'sqrt13 bracket'); const c13=div(v13,[R(r13,1000000)[0],R(s13,1000000)[1]]);
  let D=sub(add(ln2,mul(R(3,2),ln3)),add(add(ln(44,7),R(57772,100000)),mul(R(2),ln2)));
  for(let j=0;j<12;j++)D=add(D,R(2,2*j+1));
  const ds=R(29874,10000);
  ck(above(D,ds),"diagonal gamma lower bound");
  const k=30,kMid=20,b=70, a=2*k+kMid, n=2*a+b, xs=[], outer=[];
  for(let i=0;i<k;i++)outer.push(mul(edge,R(i,k)));
  for(let i=0;i<kMid;i++)outer.push(add(edge,mul(sub(shift,edge),R(i,kMid))));
  for(let i=0;i<k;i++)outer.push(add(shift,mul(edge,R(i,k))));
  xs.push(...outer);
  for(let i=0;i<b;i++)xs.push(add(d,mul(sub(u,d),R(i,b))));
  xs.push(...outer.map(x=>add(u,x)),L);
  const h=xs.slice(0,n).map((p,i)=>sub(xs[i+1],p));
  for(let x of h)ck(above(R(14,1000),x)&&above(x,Z),"mesh bound");
  const eta=R(1,1000),tol=R(1,1000);
  const high=sub(sub(ds,mul(add(c,c13),R(1,2))),R(1001*72*14*14,9*1000000));
  ck(above(high,tol),"oscillatory-space tail");
  const A=Array.from({length:n},()=>Array(n).fill(Z));
  for(let k=0;k<12;k++){
    const v=R(2*k+1,2),a2=mul(v,v),e=xs.map(t=>exminus(mul(t,v))),b=h.map(t=>sub(O,exminus(mul(t,v))));
    for(let i=0;i<n;i++)for(let j=i;j<n;j++){
      const K=i===j?div(sub(mul(v,h[i]),b[i]),a2):
        div(mul(R(1,2),mul(div(e[j],e[i+1]),mul(b[i],b[j]))),a2);
      A[j][i]=add(A[j][i],K);
    }
  }
  for(let i=0;i<n;i++)for(let j=0;j<=i;j++){
    let x=neg(mul(add(O,eta),A[i][j]));
    if(i===j)x=add(x,mul(sub(ds,tol),h[i]));
    if(i===a+b+j&&j<a)x=add(x,mul(R(1,2),mul(c,h[j]))); if(i===a+b+k+kMid+j&&j<k)x=add(x,mul(R(1,2),mul(c13,h[j])));
    A[i][j]=x;
  }
  let piv=Array(n),min=A[0][0][0];
  for(let j=0;j<n;j++){
    let d=A[j][j];for(let k=0;k<j;k++)d=sub(d,mul(mul(A[j][k],A[j][k]),piv[k]));
    ck(d[0]>0n,"LDL pivot "+j);
    if(d[0]<min)min=d[0];piv[j]=d;
    for(let i=j+1;i<n;i++){
      let s=A[i][j];for(let k=0;k<j;k++)s=sub(s,mul(mul(A[i][k],A[j][k]),piv[k]));
      A[i][j]=div(s,d);
    }
  }
  ck(min>0n,"positive minimum interval pivot");
  log(`PASS: ${n} outward LDL pivots; minimum lower endpoint ${Number(min)/Number(S)}; tail lower endpoint ${Number(high[0])/Number(S)}.`);
})(console.log);
