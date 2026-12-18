// Run with node. Cumulative offsets measure gaps, or half-gaps for odd primes.
function census(H, strict) {
  function signTape(x) {
    let a=x.slice(1).map((v,i)=>v-x[i]), s="";
    while(a.length>1) a=a.slice(1).map((v,i)=>{
      const d=v-a[i]; s+=d<0?"-":d?"+":"0"; return Math.abs(d);
    });
    return [s,a[0]];
  }
  let min=H+1, out=[];
  const fibers=new Map;
  for(let a=2;a<2*H;a++)
    for(let b=2-a%2;b<a && a+b<=2*(H-4);b+=2)
      for(let c=2-b;c<b;c+=2) {
        const u=[-a-b-c,-a+b+c,a-b+c,a+b-c];
        const sign=signTape(u)[0];
        if(strict&&sign.includes("0")) continue;
        const key=[a*a+b*b+c*c,a*b*c,(u[0]%4+4)%4,sign].join();
        if(!fibers.has(key)) fibers.set(key,[]);
        const fiber=fibers.get(key);
        for(const v of fiber) {
          const L=Math.min(u[0],v[0]), R=Math.max(u[3],v[3]), D=(R-L)/4;
          for(let j=2;j+D+2<=Math.min(min,H);j++)
            for(let x=1;x<j;x++)
              for(let y=j+D+1;y<Math.min(min,H+1);y++) {
                const A=[0,x,...u.map(z=>j+(z-L)/4),y], B=[0,x,...v.map(z=>j+(z-L)/4),y];
                for(let S=y+1;S<=Math.min(min,H);S++) {
                  A[7]=B[7]=S;
                  const [s,a]=signTape(A),[t,b]=signTape(B);
                  if(s!==t||a===b||(strict&&s.includes("0"))) continue;
                  if(S<min) {min=S;out=[];}
                  out.push([A.slice(),B.slice(),s,a,b]);
                }
              }
        }
        fiber.push(u);
      }
  return [min,out];
}
function check(res, min, n) {
  if(res[0]!==min||res[1].length!==n) throw Error(JSON.stringify(res));
  for(const [A,B,_,a,b] of res[1]) {
    for(let k=1;k<=3;k++)
      if(A.reduce((s,x)=>s+x**k,0)!==B.reduce((s,x)=>s+x**k,0)) throw Error("moment");
    if(min===113) {
      if(Math.min(a,b)!==1||Math.max(a,b)!==5) throw Error("apex");
      for(const X of [A,B]) for(const p of [2,3,5,7])
        if((new Set(X.map(x=>2*x%p)).size===p)!==[3,5].includes(p)) throw Error("wheel");
    }
  }
}
const tied=census(63,false), strict=census(113,true);
check(tied,63,2); check(strict,113,4);
console.log(JSON.stringify({tied,strict},null,2));
