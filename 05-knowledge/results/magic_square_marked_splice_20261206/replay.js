'use strict';
const ok=(a,m)=>{if(!a)throw Error(m);};
const eq=(a,b,m)=>ok(JSON.stringify(a)===JSON.stringify(b),m+': '+JSON.stringify(a));
const near=(a,b,m)=>ok(Math.abs(a-b)<1e-10*Math.max(1,Math.abs(b)),m+': '+a+' != '+b);
const perms=(a)=>!a.length?[[]]:a.flatMap((v,i)=>perms(a.filter((_,j)=>i!==j)).map(s=>[v,...s]));
const fac=n=>n<2?1:n*fac(n-1);
function edges(n){return Array.from({length:n},(_,i)=>Array.from({length:n-i-1},(_,j)=>[i,i+1+j])).flat();}
function use(n,m){const E=edges(n), k=(u,v)=>E.findIndex(([i,j])=>i===Math.min(u,v)&&j===Math.max(u,v));return (u,v)=>u<v?!(m>>k(u,v)&1):!!(m>>k(u,v)&1);}
function pack6(m){
  const a=use(6,m), P=perms([0,1,2,3,4,5]);
  const h=P.filter(w=>w.slice(1).every((v,i)=>a(w[i],v))).length;
  const cycles=k=>[...new Map(P.map(w=>w.slice(0,k)).filter(w=>w[0]===Math.min(...w)&&w.every((v,i)=>a(v,w[(i+1)%k]))).map(w=>[w+'',w])).values()];
  const tri=cycles(3), pent=cycles(5);
  const pairs=tri.reduce((t,c,i)=>t+tri.slice(i+1).filter(d=>d.every(v=>!c.includes(v))).length,0);
  ok(h===1+2*(tri.length+pent.length)+4*pairs,'Redei–Berge');
  return [tri.length,pent.length,pairs,h];
}
eq([144,148,400,404].map(pack6),[[6,8,2,37],[7,9,1,37],[7,7,2,37],[8,11,1,43]],'six-path interaction');

eq([344,345,8536,8537].map(pack6),[[8,11,1,43],[8,11,1,43],[8,11,1,43],[8,12,1,45]],'invisible individual +2 switch');

for(const m of [344,345,8536,8537]){
 const a=use(6,m),p=perms([0,1,2,3,4,5]).filter(w=>w.at(-1)===2&&w.slice(1).every((v,i)=>a(w[i],v)));
 eq([p.length,p.filter(w=>w[0]===0).length],[6,1],'joint edit retains two marked endpoint readings');
}
const mod=x=>(x%31+31)%31, sq=new Set(Array.from({length:31},(_,i)=>mod(i*i)));
function test(q,t,expected,norm){
  const P=q.map(v=>[mod(v+t),mod(v-t)]), all=[...q,...P.flat()];
  ok(new Set(all).size===9&&!all.includes(0)&&q.every(v=>sq.has(v)),'nonzero distinct AP');
  eq(P.map(row=>row.every(v=>sq.has(v))),expected,'packet square test');
  if(norm)ok(P.every(([a,b])=>sq.has(mod(a*b))),'norm passes');
}
test([25,1,8],11,[true,false,true],false);
test([28,1,5],10,[true,false,false],true);
eq([1,2,3].map(r=>1+(2*r-3)*2**(2*r-2)),[0,5,49],'Hurwitz genera');
let parts={};
for(let m=1;m<64;m++){
 const k=m.toString(2).replaceAll('0','').length;const g=Math.floor((k-1)/2);
 parts[g]=(parts[g]||0)+1;
}
eq(parts,{0:21,1:35,2:7},'Jacobian quotient genera');

function det(x){
 const a=x.map(w=>w.slice());let d=1;
 for(let i=0;i<a.length;i++){let j=i;while(j<a.length&&Math.abs(a[j][i])<1e-14)j++;
   if(j===a.length)return 0;
   if(j!==i){[a[i],a[j]]=[a[j],a[i]];d=-d;}
   d*=a[i][i];
   for(let k=i+1;k<a.length;k++){let t=a[k][i]/a[i][i];for(let l=i+1;l<a.length;l++)a[k][l]-=t*a[i][l];}
 }
 return d;
}
function inv2(a){let d=det(a);return [[a[1][1]/d,-a[0][1]/d],[-a[1][0]/d,a[0][0]/d]];}
let A=[[4,-1],[-1,5]],B=[[5,-2],[-2,4]],a=inv2(A),b=inv2(B),r=1;
for(let s of [-1,1]){
 const Q=[[4,-1,-r,0],[-1,5,0,-s],[-r,0,5,-2],[0,-s,-2,4]];
 near(det(Q)/(det(A)*det(B)),1-r*r*a[0][0]*b[0][0]-s*s*a[1][1]*b[1][1]-2*r*s*a[0][1]*b[0][1]+r*r*s*s*det(a)*det(b),'Schur determinant');
}
const L=2*Math.log((1+Math.sqrt(5))/2);
for(const w of [[1,1,1,1,1],[1,4,2,3],[1,8,6]]){
 const l=w.map(v=>v*L/w.reduce((a,b)=>a+b,0)), n=2*l.length;
 function metric(eps){
   const Q=Array.from({length:n},()=>Array(n).fill(0));
   for(let j=0;j<n;j++){
     const s=(j+1)%n,u=l[j>>1]/2,a=1/Math.tanh(u),b=(s===0?eps:1)/Math.sinh(u);
     Q[j][j]+=a;Q[s][s]+=a;Q[j][s]-=b;Q[s][j]-=b;
   }
   let mid=Q.filter((_,j)=>j%2).map(w=>w.filter((_,j)=>j%2));
   for(let j=0;j<n;j+=2)for(let i=0;i<n/2;i++)for(let k=0;k<n/2;k++)mid[i][k]-=Q[2*i+1][j]*Q[j][2*k+1]/Q[j][j];
   return [det(Q),det(mid)];
 }
 const p=metric(1),m=metric(-1);for(let j=0;j<2;j++)near(m[j]/p[j],5,'golden midpoint determinant ratio');
}

// Compare the fixed-endpoint Fourier formula with a direct Walsh transform.
const n=5,E=edges(n),N=1<<E.length,P=perms([0,1,2,3,4]).filter(w=>w[0]===0&&w.at(-1)===4);
const values=Array.from({length:N},(_,m)=>{const f=use(n,m);return P.filter(w=>w.slice(1).every((v,i)=>f(w[i],v))).length;});
let wt=values.slice();
for(let b=1;b<N;b*=2)for(let i=0;i<N;i+=2*b)for(let j=0;j<b;j++){let x=wt[i+j],y=wt[i+j+b];wt[i+j]=x+y;wt[i+j+b]=x-y;}
function form(m){
 const g=Array.from({length:n},()=>[]);let j=n,mass=1;
 const sg=w=>w.slice(1).reduce((a,v,i)=>a*(w[i]<v?1:-1),1);
 for(let k=0;k<E.length;k++)if((m>>k)&1){const [u,v]=E[k];g[u].push(v);g[v].push(u);j--;}
 if(g.some(w=>w.length>2)||g[0].length>1||g[4].length>1)return 0;
 let seen=new Set();
 for(let a=0;a<n;a++)if(g[a].length===1&&!seen.has(a)){
   let w=[a];seen.add(a);
   for(;;){let v=g[w.at(-1)].find(v=>!seen.has(v));if(v===undefined)break;seen.add(v);w.push(v);}
   const r=w.includes(0),s=w.includes(4);
   if(r&&s)return w.length===n?sg(w[0]===0?w:w.reverse()):0;
   if(!r&&!s){if(!(w.length%2))return 0;mass*=2*sg(w);}
   else {if(r?w[0]!==0:w.at(-1)!==4)w.reverse();mass*=sg(w);}
 }
 if(g.some((w,i)=>w.length&&!seen.has(i)))return 0;
 return mass*fac(j-2);
}
for(let m=0;m<N;m++)ok(wt[m]*2**(n-1)===N*form(m),'fixed endpoint coefficient '+m);
console.log('PASS: mixed +6 and +2 edits; squareclass controls; genera and quotients; signed midpoint determinants; all 1024 Walsh coefficients with fixed endpoints.');
