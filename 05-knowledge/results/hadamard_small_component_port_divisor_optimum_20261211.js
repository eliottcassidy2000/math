
function canon(out){
 const n=out.length;let color=out.map(v=>{let k=0;for(;v;v&=v-1)k++;return k});
 for(;;){const oldSize=new Set(color).size;const sig=out.map((v,i)=>{const b=new Array(n).fill(0);for(let j=0;j<n;j++)if(v>>j&1)b[color[j]]++;return color[i]+":"+b.join(",")});const keys=[...new Set(sig)].sort();color=sig.map(t=>keys.indexOf(t));if(keys.length===oldSize)break;}
 const groups=[];for(let i=0;i<n;i++)(groups[color[i]]??=[]).push(i);
 let min=2**(n*(n-1)/2);const order=[];
 function visit(g,unused){if(g===groups.length){let w=0,k=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,k++)if(out[order[i]]>>order[j]&1)w+=2**k;if(w<min)min=w;return;}
  if(!unused.length){visit(g+1,groups[g+1]??[]);return;}
  for(let i=0;i<unused.length;i++){order.push(unused[i]);visit(g,unused.filter((_,j)=>i!==j));order.pop();}
 }
 visit(0,groups[0]);return min;
}
function from(n,x){const a=Array(n).fill(0);let k=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,k++)if(x>>k&1)a[i]|=1<<j;else a[j]|=1<<i;return a;}
function isStrong(out){const n=out.length;for(let s=0;s<n;s++){let now=1<<s;for(let i=0;i<n;i++){const old=now;for(let j=0;j<n;j++)if(now>>j&1)now|=out[j];if(now===old)break;}if(now!==(1<<n)-1)return false;}return true}
function profile(out){
 const n=out.length,M=1<<n, ends=new Int32Array(n*M),h=new Int32Array(M),inc=new Int32Array(n);h[0]=1;
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(out[i]>>j&1)inc[j]|=1<<i;
 for(let s=1;s<M;s++)for(let z=s;z;z&=z-1){const v=31-Math.clz32(z&-z),t=s^(1<<v);let a=0;if(!t)a=1;else for(let y=t&inc[v];y;y&=y-1)a+=ends[t*n+31-Math.clz32(y&-y)];ends[s*n+v]=a;h[s]+=a;}
 let P2=0;for(let i=0;i<M;i++)P2+=h[i]*h[M-1-i];let t=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++){let a=out[i]>>j&1,b=out[j]>>k&1,c=out[k]>>i&1;if(a===b&&b===c)t++;}
 const H=h[M-1],x=2*t,y=H-1-x;
 const F=n<=6?[y,x,1]:[y-(P2/2**(n-6)-64-16*x-y)/3,(P2/2**(n-6)-64-16*x-y)/3,x,1];while(!F[0])F.shift();
 if(F.some(x=>x<0||!Number.isInteger(x)))throw Error("profile");
 const r=F.length-1,s=n-2*r;return {F,n,r,s,H,P2,out};
}
let masks=new Set([0]),C=new Map(),summary=[];
for(let n=2;n<=8;n++){
 let next=new Set();for(const x of masks){const o=from(n-1,x);for(let b=0;b<(1<<(n-1));b++){let out=o.slice();for(let i=0;i<n-1;i++)if(!(b>>i&1))out[i]|=1<<(n-1);out.push(b);next.add(canon(out));}}
 masks=next;let strong=0;for(const x of masks){let out=from(n,x);if(!isStrong(out))continue;strong++;let a=profile(out);C.set([a.n,a.F.join()].join(";"),a);}
 summary.push([n,masks.size,strong]);
}

const wanted=[[2,[16,10,1],[3,3,2,2]],[2,[28,16,1],[2,2,3,3]],[3,[22,44,14,1],[4,3,5,3]]].map(t=>JSON.stringify(t)).sort();
const ports=[1n,451n,2n,668n], sat=[],max=[0,0,0,0];
for(const t of C.values()){
 const vals=ports.map(k=>{
  let x=t.F.slice().reverse().reduce((v,c)=>v*k*k+BigInt(c),0n),d=0;
  while(x%3n===0n){x/=3n;d++}return d;
 });
 const z=vals.reduce((s,a)=>s+a,0);
 if(z>5*t.r)throw ["dual",t,z,vals];
 max[t.r]=Math.max(max[t.r],z);
 if(z===5*t.r)sat.push(JSON.stringify([t.r,t.F,vals]));
}
if(C.size!==1722||summary.at(-1).join()!=="8,6880,6008"||max.join()!=="0,4,10,15"||sat.sort().join("|")!==wanted.join("|"))throw Error("census");
console.log({strongProfiles:C.size,max,sat});
