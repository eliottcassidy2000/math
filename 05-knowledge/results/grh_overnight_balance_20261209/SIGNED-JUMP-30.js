(function verify(log) {
  "use strict";
  const ck=(x,s)=>{if(!x)throw Error(s)}, S=10n**75n;
  const floor=(x,y)=>{ck(y>0n,"bad denominator");let a=x/y;return x<0n&&x%y?a-1n:a;}, ceil=(x,y)=>-floor(-x,y);
  const R=(x,y=1)=>[floor(BigInt(x)*S,BigInt(y)),ceil(BigInt(x)*S,BigInt(y))],Z=R(0),O=R(1);
  const add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b));
  const mul=(a,b)=>{let t=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return[floor(t.reduce((a,b)=>a<b?a:b),S),ceil(t.reduce((a,b)=>a>b?a:b),S)];};
  const inv=a=>{ck(a[0]>0n,"positive divisor interval");return[floor(S*S,a[1]),ceil(S*S,a[0])];},div=(a,b)=>mul(a,inv(b));
  const above=(a,b)=>a[0]>b[1];
  const minI=(a,b)=>[a[0]<b[0]?a[0]:b[0],a[1]<b[1]?a[1]:b[1]];
  const sqrtI=n=>{ const x=BigInt(n)*S*S; let a=x,b=(a+1n)/2n; while(b<a){a=b;b=(a+x/a)/2n;} return [a,a+1n]; };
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

  // 16 atan(1/5)-4 atan(1/239) = pi; 12 terms give lower sums.
  const atanI=x=>{
    let q=x,b=mul(x,x),s=Z;
    for(let i=0;i<12;i++){
      const a=mul(q,R(1,2*i+1));s=i%2?sub(s,a):add(s,a);q=mul(q,b);
    }
    return [s[0],add(s,mul(q,R(1,25)))[1]];
  };
  const pi=sub(mul(R(16),atanI(R(1,5))),mul(R(4),atanI(R(1,239))));
  ck(above(R(355,113),pi)&&above(pi,R(3)),"Machin pi bracket");
  const n=200,m=760,mhigh=100,cutoff=30,margin=R(1,1000),eta=R(13,100),beta=R(33,10);
  const L=ln(cutoff),h=mul(L,R(1,n)),u2=ln(2),u3=ln(3);
  let gh=Z;for(let i=1;i<=1000;i++)gh=add(gh,R(1,i));
  const gammaUpper=R(5772162,10000000);
  ck(above(gammaUpper,sub(sub(gh,mul(R(3),ln(10))),R(1,2002))),"Euler constant bracket");
  let D=sub(add(u2,mul(R(3,2),u3)),add(add(ln(710,113),gammaUpper),mul(R(2),u2)));
  let Dhi=D;
  for(let j=0;j<m;j++){D=add(D,R(2,2*j+1));if(j<mhigh) Dhi=add(Dhi,R(2,2*j+1));}
  const ds=D;
  const clocks=[];
  for(let p=5;p<cutoff;p++){
    let prime=true;for(let j=2;j*j<=p;j++)if(p%j===0){prime=false;break;}
    if(!prime)continue;
    let roots=0;for(let x=0;x<p;x++)if(x*x*x%p===2)roots++;
    ck(roots===0||roots===1||roots===3,"cubic Frobenius");
    let root=sqrtI(p);for(let j=1,r=p;r<cutoff;j++,r*=p){
      const trace=roots===3?2:roots===1?(j%2?0:2):(j%3?-1:2);
      if(!trace)continue;
      const den=j%2?mul(root,R(p**Math.floor(j/2))):R(p**(j/2));
      const a=div(mul(R(-trace),ln(p)),den);
      clocks.push({r,u:mul(R(j),ln(p)),a,abs:trace<0?a:neg(a)});
    }
  }
  ck(clocks.map(x=>x.r).sort((a,b)=>a-b).join(",")==="7,13,19,25","active rows");
  let norm=Z;
  for(const {u,abs} of clocks){ck(above(u,mul(R(1,2),L)),"disjoint shift strips");norm=add(norm,mul(R(1,2),abs));}
  const h2=mul(h,h),mu=mul(h2,R(mhigh*mhigh,18));
  const high=sub(sub(sub(Dhi,norm),mu),beta);
  ck(above(high,margin),"high-space certificate");
  // Normalized cell indicators. ||(I-P)K P|| <= h/2 by the half-integer Mittag-Leffler sum..
  const gammaLoss=div(mul(mul(add(O,inv(eta)),h2),R(1,4)),beta);
  const base=sub(sub(ds,margin),gammaLoss);
  const A=Array.from({length:n},()=>Array(n).fill(Z));
  const toe=Array(n).fill(Z);
  for(let a=0;a<m;a++){
    const v=R(2*a+1,2),vh=mul(v,h),a2=mul(v,v),q=exminus(vh),b=sub(O,q);
    const k0=div(sub(vh,b),mul(a2,h));
    toe[0]=sub(toe[0],k0);
    let w=div(mul(R(1,2),mul(b,b)),mul(a2,h));
    for(let d=1;d<n;d++,w=mul(w,q))toe[d]=sub(toe[d],w);
  }
  for(let i=0;i<n;i++)for(let j=0;j<=i;j++)A[i][j]=i===j?add(toe[0],base):toe[i-j];
  // A signed half-clock applied to one target cell has two values,
  // separated at t, and the jump row (-1,+1).
  const jumps=Array.from({length:n},()=>[]);
  for(const {u,a} of clocks)for(const sg of [-1,1]){
    const z=div(mul(R(sg),u),h), k0=floor(z[0],S),k1=floor(z[1],S);
    ck(k0===k1,"breakpoint belongs to determined cell");
    const k=Number(k0),t=sub(R(k+1),z), c=mul(R(1,2),a);
    ck(above(t,Z)&&above(O,t),"interior fractional breakpoint");
    for(let i=0;i<n;i++){
      const j=i+k, l=j+1;
      if(j>=0&&j<n&&j<=i)A[i][j]=add(A[i][j],mul(c,t));
      if(l>=0&&l<n&&l<=i)A[i][l]=add(A[i][l],mul(c,sub(O,t)));
      const v=[[j,-1],[l,1]].filter(([x])=>x>=0&&x<n);
      if(v.length)jumps[i].push({t,c,v});
    }
  }
  const covScale=neg(div(add(O,eta),beta));
  for(const row of jumps)for(const s of row)for(const t of row){
    const g=mul(mul(covScale,mul(s.c,t.c)),sub(minI(s.t,t.t),mul(s.t,t.t)));
    for(const [a,w] of s.v)for(const [b,z] of t.v)if(a>=b)A[a][b]=add(A[a][b],w===z?g:neg(g));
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
  const approx=x=>Number(x)/Number(S);
  log("PASS: log "+cutoff+"; "+n+" outward LDL pivots; minimum lower endpoint "+approx(min)+"; high lower endpoint "+approx(high[0])+".");
})(console.log);
