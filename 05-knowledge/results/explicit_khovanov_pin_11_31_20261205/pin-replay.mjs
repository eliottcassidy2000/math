const mod=(x,p)=>(x%p+p)%p;
function field(p,d=0){
  const q=d?p*p:p;
  const add=(x,y)=>mod(x%p+y%p,p)+p*mod(Math.floor(x/p)+Math.floor(y/p),p);
  const neg=x=>mod(-(x%p),p)+p*mod(-Math.floor(x/p),p);
  const sub=(x,y)=>add(x,neg(y));
  const mul=(x,y)=>{let a=x%p,b=Math.floor(x/p),c=y%p,e=Math.floor(y/p);return mod(a*c+d*b*e,p)+p*mod(a*e+b*c,p)};
  function pow(x,n){if(n<0)return pow(inv(x),-n);let v=1;while(n){if(n%2)v=mul(v,x);x=mul(x,x);n=Math.floor(n/2);}return v;}
  function inv(x){if(!x)throw Error('zero');return pow(x,q-2);}
  const div=(x,y)=>mul(x,inv(y));
  const I=[1,0,0,1], M=(a,b)=>[add(mul(a[0],b[0]),mul(a[1],b[2])),add(mul(a[0],b[1]),mul(a[1],b[3])),add(mul(a[2],b[0]),mul(a[3],b[2])),add(mul(a[2],b[1]),mul(a[3],b[3]))], D=a=>sub(mul(a[0],a[3]),mul(a[1],a[2])), Mi=a=>[a[3],neg(a[1]),neg(a[2]),a[0]], Tr=a=>add(a[0],a[3]);
  function MP(a,n){if(n<0)return MP(Mi(a),-n);let v=I;while(n){if(n%2)v=M(v,a);a=M(a,a);n=Math.floor(n/2);}return v;}
  const eq=(a,b)=>a.every((v,i)=>v===b[i]); const check=(x,msg)=>{if(!x)throw Error(msg)};
  const scal=x=>mod(x,p);
  function knot(n,u,v,theta){
    check(D(u)===1&&D(v)===1,'det'); const G=MP(M(Mi(u),v),2), W=M(M(M(u,G),Mi(u)),Mi(G)), V=MP(W,n), s=Tr(W), t=Tr(M(u,Mi(v))),c=Tr(u);
    check(Tr(v)===c&&eq(M(M(V,u),Mi(V)),v),'relation');
    const La=M(M(M(Mi(G),Mi(V)),G),V); check(eq(M(La,u),M(u,La)),'centralizer');
    const h=div(sub(pow(Tr(La),2),scal(4)),sub(pow(c,2),scal(4)));
    check(s===add(theta,inv(theta))&&sub(pow(s,2),scal(4))&&t&&sub(t,2)&&h&&c,'open');
    const den=sub(theta,inv(theta)), S=k=>div(sub(pow(theta,k+1),pow(theta,-k-1)),den);
    const z=inv(t), L=div(sub(1,div(S(n-2),S(n-1))),sub(s,2)), a=add(1,mul(2,L));
    check(!add(sub(pow(z,2),mul(a,z)),L)&&sub(mul(2,z),a),'simple root');
    return {s,t,c,h,theta,q0:u[0],q1:u[3],longitude:Tr(La)};
  }
  const pol=(obj)=>new Map(Object.entries(obj).filter(e=>e[1]).map(([k,v])=>[+k,v]));
  function pa(a,b){const c=new Map(a);for(const [i,v] of b){let t=add(c.get(i)||0,v);if(t)c.set(i,t);else c.delete(i);}return c;}
  const pm=(a,b)=>{let c=new Map();for(const [i,u] of a)for(const [j,v] of b)c=pa(c,new Map([[i+j,mul(u,v)]]));return c;};
  const ps=(a,x)=>pm(a,pol({0:scal(x)}));
  const pp=(a,n)=>n?pm(a,pp(a,n-1)):pol({0:1});
  const deg=a=>Math.max(...a.keys());
  const shift=(a,j)=>new Map([...a].map(([i,v])=>[i+j,v]));
  function gcd(a,b){while(b.size){const k=deg(b);while(a.size&&deg(a)>=k){let j=deg(a);a=pa(a,pm(b,pol({[j-k]:neg(div(a.get(j),b.get(k)))})));}[a,b]=[b,a];}return a;}
  function quartic(q0,Q0,h,H){
    const c=add(q0,inv(q0)), C=add(Q0,inv(Q0)), cd=sub(scal(4),pow(c,2));
    const x0=div(2,mul(h,cd)), y0=div(mul(c,x0),2);
    const v=add(sub(add(pow(x0,2),pow(y0,2)),mul(c,mul(x0,y0))),sub(pow(c,2),scal(4)));
    const b=sub(div(sub(x0,2),h),v);check(b,'b');
    const invM=q=>{let u=inv(sub(q,inv(q)));return [mul(neg(inv(q)),u),mul(q,u),neg(u),u]};
    const [a,b1,g,d1]=invM(q0), [alpha,beta,gamma,epsilon]=invM(Q0);
    const x=pol({1:a,0:x0,'-1':mul(b1,b)}), y=pol({1:g,0:y0,'-1':mul(d1,b)});
    const BB=pa(pm(pa(y,pol({0:neg(2)})),pol({0:inv(H)})),pol({0:sub(scal(4),pow(C,2))}));
    check(BB.has(1)&&BB.has(-1),'B endpoints');
    const A=pa(pp(x,2),pol({0:neg(scal(4))}));
    const a4=pm(A,pol({0:pow(alpha,2)})), a3=pol({0:mul(scal(4),gamma)}),
    a2=pa(pa(pm(pm(A,BB),pol({0:mul(2,mul(alpha,beta))})),ps(A,-4)),pol({0:scal(-8)})),
    a1=pm(BB,pol({0:mul(scal(4),epsilon)})),a0=pm(pm(A,pp(BB,2)),pol({0:pow(beta,2)}));
    const I=shift(pa(pa(ps(pm(a4,a0),12),ps(pm(a3,a1),-3)),pp(a2,2)),6);
    const J=shift(pa(pa(pa(pa(ps(pm(pm(a4,a2),a0),72),ps(pm(pm(a3,a2),a1),9)),ps(pm(a4,pp(a1,2)),-27)),ps(pm(a0,pp(a3,2)),-27)),ps(pp(a2,3),-2)),9);
    const rem=gcd(new Map(J),new Map(I));
    check(deg(I)===12&&deg(J)===18&&deg(rem)===0&&Math.min(...I.keys())>=0&&Math.min(...J.keys())>=0,'degree or gcd');
    return {b,gcd:rem.get(0),i:Array.from({length:13},(_,k)=>I.get(k)||0),j:Array.from({length:19},(_,k)=>J.get(k)||0)};
  }
  function input(q0,t){const q1=inv(q0),c=add(q0,q1),a=div(sub(t,mul(q0,c)),sub(q1,q0)), e=sub(c,a);return [[q0,0,0,q1],[a,1,sub(mul(a,e),1),e]];}
  return {knot,quartic,input};
}
const F=field(5,2), u=[15,0,0,5], a=[u,[11,1,1,14],9], b=[u,[10,1,2,10],18], C=field(101);
function replay(sign){
  const [m,n]=sign===1?[a,b]:[b,a], f=F.knot(22*sign,...m),g=F.knot(62*sign,...n);
  const ds=sign===1?[[81,85,70],[76,79,49]]:[[34,5,47],[76,1,60]];
  const [v,w]=ds.map(([theta,t,q],i)=>C.knot(sign*(i?62:22),...C.input(q,t),theta));
  const run=(ff,i,j)=>Object.fromEntries([i.q0,i.q1].flatMap(x=>[j.q0,j.q1].map(y=>[x+','+y,ff.quartic(x,y,i.h,j.h)])));
  return {f,g,small:run(F,f,g),v,w,large:run(C,v,w)};
}
const results=[replay(1),replay(-1)];

console.log(JSON.stringify(results,null,2));
