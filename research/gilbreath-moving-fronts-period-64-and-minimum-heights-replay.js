function scan(M,K,limit=6e6){
 const nxt=(a,b)=>Math.abs(Math.abs(a-b[0])-Math.abs(b[0]-b[1]));
 let R=[];for(let a=0;a<=M;a++)for(let b=0;b<=(a||M);b++)R.push({p:1,a:[a],b:[b],ini:[a,b]});
 let rep=[];
 for(let k=3;k<=K;k++){
 let S=[],max=0,best,c={};
 for(const v of R){let p=v.p,ret=[];
 for(let x=0;x<=M;x++){let z=x;for(let t=0;t<p;t++)z=Math.abs(Math.abs(z-v.b[t])-Math.abs(v.b[t]-v.a[t]));ret[x]=z;}
 for(let x=0;x<=M;x++){let y=ret[x];if(ret[y]!==x||y<x)continue;let h=y===x?p:2*p;if(k>=5&&h!==(1<<(k-3)))continue;let aa=[],bb=[],q=x;
 for(let t=0;t<h;t++){let j=t%p;aa.push(v.b[j]);bb.push(q);q=Math.abs(Math.abs(q-v.b[j])-Math.abs(v.b[j]-v.a[j]));}
 let ni=[...v.ini,x];if(h>max){max=h;best=ni;}c[h]=(c[h]??0)+1;S.push({p:h,a:aa,b:bb,ini:ni});if(S.length>limit)throw Error('limit');}
 }
 rep.push({k,max,best,c,len:S.length});R=S;
 }
 return rep;
}
for(const [M,K,c] of [[7,6,0],[10,7,0],[26,8,0],[27,8,2],[39,9,0],[40,9,2]]){
  const z=scan(M,K).at(-1);
  if(z.k!==K||z.len!==c)throw Error([M,K,z.len]);
  console.log(M,K,z.len,z.best);
}
function orbit(a){
 const seed=String(a);let t=0;
 do{a=a.map((x,i)=>Math.abs(Math.abs(x-(a[i-1]??0))-Math.abs((a[i-1]??0)-(a[i-2]??0))));t++;}
 while(String(a)!==seed&&t<1000);
 return t;
}
for(const [v,p] of [[[1,0,0,0,0],4],[[8,0,0,7,2,0],8],[[11,0,0,9,2,0,2],16],
 [[27,0,0,22,5,1,7,1],32],[[40,13,19,0,6,2,0,2,0],64]])
 if(orbit(v)!==p)throw Error(v);
