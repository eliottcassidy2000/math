
const ok=x=>{if(!x)throw Error("check failed");};
const isprime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true};
const sq=(a,b)=>a!==b&&Number.isInteger(Math.sqrt(a+b));
function primeGraph(n){
 const P=Array.from({length:n-1},(_,i)=>i+2).filter(isprime),unseen=new Set(P),sizes=[];
 while(unseen.size){const x=[...unseen][0], comp=[x];unseen.delete(x);
  for(const v of comp)for(const w of unseen)if(sq(v,w)){unseen.delete(w);comp.push(w);}
  sizes.push(comp.length);
 }
 const left=P.filter(v=>v===2||v%4===1).length;
 return [P.length,left,P.length-left,sizes.sort((a,b)=>b-a),P.filter(v=>sq(n,v))];
}
for(const [n,want] of [
 [25,[9,4,5,[5,2,2],[11]]],
 [100,[25,12,13,[22,1,1,1],[]]],
 [101,[26,13,13,[22,2,1,1],[43]]],
 [256,[54,25,29,[48,1,1,1,1,1,1],[]]],
 [257,[55,26,29,[50,1,1,1,1,1],[67,227]]]
])ok(JSON.stringify(primeGraph(n))===JSON.stringify(want));
for(const [v,want] of [[18,[7]],[19,[6,17]],[20,[5,16]],[21,[4,15]]])
 ok(JSON.stringify(Array.from({length:v-1},(_,i)=>i+1).filter(w=>sq(v,w)))===JSON.stringify(want));
const shift=(a,b,c,d,x)=>{const mod=n=>(n%19+19)%19;
 const y=x===19?a:mod(a*x+b),z=x===19?c:mod(c*x+d);
 return z===0?19:Array.from({length:19},(_,i)=>i).find(i=>mod(z*i)===y);
};
const M=Array.from({length:20},(_,i)=>i);
const A=M.map(x=>shift(0,-1,1,0,x)),B=M.map(x=>shift(1,6,6,-1,x));
for(const x of M)ok(A[A[x]]===x&&B[B[x]]===x&&A[B[x]]===B[A[x]]&&new Set([x,A[x],B[x],A[B[x]]]).size===4);
const orbits=[];for(const x of M)if(!orbits.flat().includes(x))orbits.push([x,A[x],B[x],A[B[x]]]);
ok(orbits.length===5);
const mul4=(s,t)=>{let u=(s&1)*t;if(s&2)u^=(t&2)?((t<<1)^7):(t<<1);return u;};
const blocks=Array.from({length:16},(_,i)=>{const x=i>>2,y=i&3;return [0,1,2,3].map(s=>x^mul4(s,y)).concat(y);});
for(let i=0;i<16;i++)for(let j=i+1;j<16;j++)ok(blocks[i].filter((x,s)=>x===blocks[j][s]).length===1);
for(let k=1;k<4;k++)for(const v of blocks)ok(!blocks.some(w=>w.every((x,s)=>x===(v[s]^k))));
const res=new Set(Array.from({length:9},(_,i)=>(i+1)**2%19));
const C=M.map(i=>M.map(j=>i===j?0:i===19?1:j===19?-1:res.has((j-i+19)%19)?1:-1));
for(const i of M)for(const j of M)
 ok(C[i][j]===-C[j][i]&&C[i].reduce((s,x,k)=>s+x*C[j][k],0)===(i===j?19:0));

function paths(a){
 const n=a.length, N=1<<n,dp=new Uint32Array(N*n);
 for(let m=1;m<N;m++)for(let x=m;x;x&=x-1){const p=x&-x,i=31-Math.clz32(p),prev=m^p;let h=0;if(!prev)h=1;
 else for(let y=prev&~a[i];y;y&=y-1)h+=dp[prev*n+31-Math.clz32(y&-y)];
 dp[m*n+i]=h;}
 return dp.slice((N-1)*n).reduce((a,b)=>a+b,0);
}

function ledger(a){
 const n=a.length, cycles=[];
 for(let v=0;v<n;v++){
  function visit(last,mask,k){
   if(k>=3&&(k&1)&&(a[last]>>v&1))cycles.push([mask,k]);
   for(let w=v+1;w<n;w++)if(!(mask>>w&1)&&(a[last]>>w&1))visit(w,mask|(1<<w),k+1);
  }
  visit(v,1<<v,1);
 }
 let packs=0;for(let i=0;i<cycles.length;i++)for(let j=i+1;j<cycles.length;j++)if(!(cycles[i][0]&cycles[j][0]))packs++;
 return [cycles.filter(([,k])=>k===3).length,cycles.filter(([,k])=>k===5).length,packs];
}
const witnesses=[
 [[30,4,8,18,6],[22,4,8,19,6],[0,3],[5,9],[[2,0,0],[3,1,0]]],
 [[38,4,8,19,39,14],[38,12,8,17,39,14],[1,3],[19,23],[[5,4,0],[6,5,0]]]
];
for(const [a,b,[i,j],h,w] of witnesses){
 for(let v=0;v<a.length;v++)ok((a[v]^b[v])===(v===i?1<<j:v===j?1<<i:0));
 ok(JSON.stringify([paths(a),paths(b)])===JSON.stringify(h));
 ok(JSON.stringify([ledger(a),ledger(b)])===JSON.stringify(w));
}
ok([2,4,5,10].reduce((a,b)=>a+b,0)===21);
function scan(n,lo,hi){
 const E=[];for(let i=0;i<n;i++)for(let j=i+2;j<n;j++)E.push([i,j]);
 const P=[],W=[];
 for(let m=0;m<1<<E.length;m++){
  const a=Array(n).fill(0);for(let i=0;i+1<n;i++)a[i]|=1<<(i+1);
  E.forEach(([i,j],k)=>{if(m>>k&1)a[i]|=1<<j;else a[j]|=1<<i;});
  W.push(a);P.push(paths(a));
 }
 const sig={};
 for(let m=0;m<P.length;m++)if(P[m]===lo)for(let k=0;k<E.length;k++){
  const j=m^(1<<k);if(P[j]!==hi)continue;
  const a=ledger(W[m]),b=ledger(W[j]),d=b.map((x,i)=>x-a[i]).join(',');
  sig[d]=(sig[d]??0)+1;
 }
 return [[...new Set(P)].sort((a,b)=>a-b),sig];
}

const altA=[54,4,8,19,38,14],altB=[22,4,8,19,38,15];
ok(paths(altA)===19&&paths(altB)===23);
ok(JSON.stringify([ledger(altA),ledger(altB)])==="[[5,4,0],[5,4,1]]");
ok(JSON.stringify(altA.map((x,i)=>x^altB[i]))==="[32,0,0,0,0,1]");
ok(JSON.stringify(scan(4,5,9))==="[[1,3,5],{}]");
ok(JSON.stringify(scan(5,5,9))==='[[1,3,5,9,11,13,15],{"1,1,0":14}]');
ok(JSON.stringify(scan(6,19,23)[1])==='{"1,1,0":56,"0,0,1":28}');
console.log("Verified prime cuts, conference and transversal data, and minimal-straddle census.");
