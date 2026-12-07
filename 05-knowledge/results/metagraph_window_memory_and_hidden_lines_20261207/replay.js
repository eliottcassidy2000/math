/* node replay.js */
const ok=(x,m)=>{if(!x)throw Error(m||"replay failed");};
const m=n=>Math.max(0,(n-1)*(n-2)/2);
const chords=n=>{const e=[];for(let i=0;i<n;i++)for(let j=i+2;j<n;j++)e.push([i,j]);return e;};
function rows(n,k){const r=Array(n).fill(0);for(let i=0;i+1<n;i++)r[i]|=1<<(i+1);chords(n).forEach(([i,j],a)=>{if(k>>a&1)r[i]|=1<<j;else r[j]|=1<<i;});return r;}
function win(r,a,k){return chords(k).reduce((s,[i,j],h)=>s+((r[i+a]>>(j+a)&1)<<h),0);}
function blue(r,a,k){return chords(k).every(([i,j])=>(r[a+i]>>(a+j)&1)===(r[a+k-1-j]>>(a+k-1-i)&1));}
function canon(r) {
 const n=r.length,deg=r.map(v=>{let d=0;for(;v;v&=v-1)d++;return d;});let best=Infinity;
 const ord=[];
 function go(ms,c){if(ord.length===n){best=Math.min(best,c);return;}let dmin=Infinity;
 for(let i=0;i<n;i++)if(!(ms>>i&1))dmin=Math.min(dmin,deg[i]);
 for(let i=0;i<n;i++)if(!(ms>>i&1)&&deg[i]===dmin){let z=c;for(const v of ord)z=2*z+(r[v]>>i&1);ord.push(i);go(ms|1<<i,z);ord.pop();}}
 go(0,0);return best;
}
const converse=r=>r.map((v,i)=>((1<<r.length)-1)^v^(1<<i));
const merged=r=>Math.min(canon(r),canon(converse(r)));
const triangles=r=>{let t=0;for(let i=0;i<r.length;i++){let d=0;for(let z=r[i];z;z&=z-1)d++;t-=d*(d-1)/2;}let n=r.length;return t+n*(n-1)*(n-2)/6;};
for(let n=3;n<=5;n++){
 const N=2**m(n), A=Array.from({length:N},()=>Array(N).fill(0));
 for(let s=0;s<2**m(n+1);s++){let r=rows(n+1,s);A[win(r,0,n)][win(r,1,n)]++;}
 let B=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>+(i===j)));
 for(let L=1;L<=n-2;L++){
  B=B.map(row=>row.map((_,j)=>row.reduce((a,v,i)=>a+v*A[i][j],0)));
  for(let i=0;i<N;i++)for(let j=0;j<N;j++)
   ok(B[i][j]===(win(rows(n,i),L,n-L)===win(rows(n,j),0,n-L)?2**(L*(L+1)/2):0),"transfer");
 }
 if(n===4){const C=rows(n,0),D=rows(n,4),TT=merged(rows(n,7));ok(canon(C)===canon(D),"source class");
 for(let i=0;i<N;i++)ok(i!==7||merged(rows(n,i))===TT);
 const weigh=a=>A[a].reduce((v,x,j)=>v+(merged(rows(n,j))===TT?x:0),0);
 ok(weigh(0)===0&&weigh(4)===2,"nonlumpable");}
}
for(let n=4;n<=7;n++){
 let hit=0;
 for(let c=0;c<2**m(n);c++){
  const r=rows(n,c);let yes=true;
  for(let w=3;w<n;w++)for(let a=0;a+w<=n;a++)if(!blue(r,a,w))yes=false;
  if(yes&&!blue(r,0,n))hit++;
 }
 ok(hit===2**(n-2),"hidden frame count");
 for(let w=3;w<n;w++){
  let hits=0;for(let c=0;c<2**m(n);c++){
   const r=rows(n,c);let b=true;for(let a=0;a+w<=n;a++)if(!blue(r,a,w))b=false;if(b)hits++;}
  let e=(n-w+2)*(n-w+1)/2;for(let d=2;d<=w-2;d++)e+=1+((w-d)&1);ok(hits===2**e,"window formula");
 }
}
for(let n=3;n<=5;n++){
 const down=rows(n,0), N=n+2;let total=0, blues=0;
 for(let u=0;u<2**m(N);u++){
  const R=rows(N,u);if(win(R,1,n)!==win(down,0,n))continue;
  total++;if(blue(R,0,N))blues++;
 }
 ok(total===2**(2*n-1)&&blues===2**n,"two-ended lifts");
}
const table=[];
for(let n=4;n<=9;n++){
 let pairs=new Map,adj=new Map,loops=0;
 const e=chords(n);
 for(let d=0;d<2**(n-4);d++){
  let k=0;e.forEach(([i,j],s)=>{
   let h=j-i;
   const f=h===n-1?0:h===n-2?+(i===1):d>>(h-2)&1;
   k|=f<<s;
  });
  const x=rows(n,k), y=rows(n,k^((1<<m(n))-1));
  let wt=0;for(let z=d;z;z&=z-1)wt++;
  ok(triangles(y)-triangles(x)===2*wt-(n-3),"triangle jump");
  const a=merged(x),b=merged(y),key=a<=b?a+","+b:b+","+a;
  pairs.set(key,(pairs.get(key)||0)+1);if(a===b)loops++;
  if(!adj.has(a))adj.set(a,new Set());if(!adj.has(b))adj.set(b,new Set());adj.get(a).add(b);adj.get(b).add(a);
 }
 let seen=new Set,parts=[];
 for(const x of adj.keys())if(!seen.has(x)){let Q=[x];seen.add(x);for(let j=0;j<Q.length;j++)for(const v of adj.get(Q[j]))if(!seen.has(v)){seen.add(v);Q.push(v);}parts.push(Q.length);}
 table.push([n,2**(n-4),pairs.size,adj.size,loops,parts.filter(x=>x!==2).sort((a,b)=>a-b)]);
}
ok(JSON.stringify(table)===JSON.stringify([[4,1,1,2,0,[]],[5,2,2,3,1,[1]],[6,4,4,6,0,[4]],[7,8,8,15,0,[3]],[8,16,16,28,0,[3,5]],[9,32,32,60,0,[3,3,4]]]),"exact census");
console.log(JSON.stringify(table));
