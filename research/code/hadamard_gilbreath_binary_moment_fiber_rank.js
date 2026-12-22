
function local(target,width=400){let L=target-50000,root=Math.floor(Math.sqrt(target)),base=new Uint8Array(root+1);for(let p=2;p*p<=root;p++)if(!base[p])for(let n=p*p;n<=root;n+=p)base[n]=1;let f=new Uint8Array(target-L+1);for(let p=2;p<=root;p++)if(!base[p])for(let n=Math.max(p*p,Math.ceil(L/p)*p);n<=target;n+=p)f[n-L]=1;let P=[];for(let p=L|1;p<=target;p+=2)if(!f[p-L])P.push(p);if(P.at(-1)!==target)throw Error("not prime");let G=P.slice(-width-3).slice(1).map((p,i)=> (p-P.slice(-width-3)[i])/2);
 let D=[];for(let g of G.slice(0,-1)){let z=[g];for(let i=1;i<=D.length;i++)z[i]=Math.abs(z[i-1]-D[i-1]);D=z;}
 let v=G.at(-1),Z=[v],s=D.findLastIndex(x=>x>1)+1;for(let i=1;i<=D.length;i++)Z[i]=Math.abs(Z[i-1]-D[i-1]);let e=Z.findIndex((x,i)=>i>=s&&x<=1);if(e<0)throw Error("short");return {target,s,e,v:Z[s],tail:D.slice(s,e),last:Z.findLastIndex(x=>x>1)+1,G:G.slice(-8)};
}
function pop(x){let n=0;while(x){x&=x-1;n++}return n}
function anf(f){let a=f.slice(),k=Math.log2(a.length);for(let j=0;j<k;j++)for(let i=0;i<a.length;i++)if(i>>j&1)a[i]^=a[i^(1<<j)];return a}
function cert(f,mode){let n=f.length,k=Math.log2(n),support=f.flatMap((v,x)=>v?[x]:[]),wt=support.length;if(!wt)return null;
function chk(g,S,basis){let a=anf(g),deg=Math.max(...a.flatMap((v,i)=>v?[pop(i)]:[]),-1);if(deg>(mode==="const"?0:2))return null;let g0=g[0],B=(x,y)=>g[x^y]^g[x]^g[y]^g0,bb=Array.from({length:Math.log2(g.length)},(_,i)=>1<<i),rank=0,sign=g0;for(;;){let pa=null;for(let i=0;i<bb.length&&!pa;i++)for(let j=i+1;j<bb.length;j++)if(B(bb[i],bb[j])){pa=[i,j];break}if(!pa)break;let[i,j]=pa,u=bb[i],v=bb[j];sign^=(g[u]^g0)&(g[v]^g0);bb=bb.filter((_,k)=>k!==i&&k!==j).map(w=>w^(B(w,v)?u:0)^(B(w,u)?v:0));rank+=2}let walsh=bb.some(w=>g[w]!==g0)?0:(sign?-1:1)*2**(Math.log2(g.length)-rank/2);if((g.length-walsh)/2!==wt)throw Error('quadratic weight');return {S,basis,deg,wt,glen:g.length,rank,walsh}}
 {let z=chk(f,[],Array.from({length:k},(_,i)=>1<<i));if(z)return z;if(mode==="quad")return null;}
 let bad=new Uint8Array(n);for(let i of support)for(let j of support)if(i!==j)bad[i^j]=1;
 function quotient(S,span){let rep=[],seen=new Uint8Array(n);for(let i=0;i<n;i++)if(!seen[i]){rep.push(i);for(let j of span)seen[i^j]=1}
 // canonical complement whose sums give quotient cosets
 let basis=[],closure=new Uint8Array(n);for(let x of span)closure[x]=1;
 for(let i=1;i<n;i++)if(!closure[i]){basis.push(i);let old=[];for(let j=0;j<n;j++)if(closure[j])old.push(j);for(let j of old)closure[i^j]=1}
 let vals=Array.from({length:1<<basis.length},(_,i)=>{let x=0;for(let j=0;j<basis.length;j++)if(i>>j&1)x^=basis[j];let y=0;for(let s of span)y^=f[x^s];return y});
 if(vals.reduce((a,b)=>a+b,0)!==wt)throw Error("tight");return chk(vals,S,basis)
 }
 if(wt>n/2)return null;
 let search=[];if(mode==="const"||mode==="coord"){for(let s=1;s<n;s++){let span=[];for(let v=s;;v=(v-1)&s){span.push(v);if(!v)break}if(span.some(x=>bad[x])||span.length*wt>n)continue;let S=Array.from({length:k},(_,i)=>1<<i).filter(x=>s&x);let z=quotient(S,span);if(z)return z}return null;}
 if(mode==="affine"){function rec(S,span){if(S.length){let z=quotient(S,span);if(z)return z}if(2*span.length*wt>n)return null;let mx=Math.max(...span);for(let a=mx+1;a<n;a++){let newS=span.map(x=>x^a);if(newS.some(x=>x<a||bad[x]))continue;let z=rec(S.concat(a),span.concat(newS));if(z)return z}return null}return rec([],[0])}
}
function dp(T,mode){let n=T.length,d=Array(n+1).fill(Infinity),ch=[];d[n]=0;for(let i=n-1;i>=0;i--){if(!T[i]){d[i]=d[i+1];ch[i]={n:1,wt:0}}for(let l=1;l<=n-i;l*=2){let f=T.slice(i,i+l),p=cert(f,mode);if(p&&1+d[i+l]<d[i]){d[i]=1+d[i+l];ch[i]={n:l,...p}}}}let parts=[];for(let i=0;i<n;){if(!ch[i])throw Error("no cert");let c=ch[i];if(c.wt)parts.push({i,...c});i+=c.n}return {cost:d[0],parts}}

function rank(A){A=A.slice();let r=0;for(let k=0;k<A.length;k++){let j=A.findIndex((v,i)=>i>=r&&(v>>>k&1));if(j<0)continue;[A[r],A[j]]=[A[j],A[r]];for(let i=r+1;i<A.length;i++)if(A[i]>>>k&1)A[i]^=A[r];r++}return r}
function moment(f,d){let n=f.length,k=Math.log2(n);let mon=Array.from({length:n},(_,i)=>i).filter(i=>pop(i)<=d);
let M=Array(mon.length).fill(0), masks=new Set; for(let i=0;i<mon.length;i++)for(let j=0;j<mon.length;j++){let b=mon[i]|mon[j];masks.add(b);let v=0;for(let t=0;t<n;t++)if((t&b)===b)v^=f[t];if(v)M[i]|=1<<j}
let r=rank(M);let alt=!(M.some((v,i)=>v>>>i&1));let bound=r+(r&&alt?2:0);return {r,alt,bound,cost:masks.size,M}}

function sp(r){let z=1n;for(let j=1;j<=r/2;j++)z*=2n**BigInt(2*j-1)*(2n**BigInt(2*j)-1n);return z}
function fac(n){let z=1n;for(let i=2;i<=n;i++)z*=BigInt(i);return z}
function multiplicity(k,r,alt){if(!r)return 1n;if(alt)return 2n**BigInt(k)*sp(r)/fac(r+2);return (r%2?sp(r-1):2n**BigInt(r-1)*sp(r-2))/fac(r)}
for(let k=0;k<=4;k++){let n=1<<k,tab=new Map();for(let a=0;a<2**n;a++){let z=moment(Array.from({length:n},(_,j)=>a>>j&1),1),w=pop(a),key=z.M.join(','),old=tab.get(key);if(!old||w<old.w)tab.set(key,{w,c:1,z});else if(w===old.w)old.c++}
let strata={};for(let {w,c,z} of tab.values()){if(w!==z.bound||BigInt(c)!==multiplicity(k,z.r,z.alt))throw Error('minimum or fiber count failed '+JSON.stringify({k,w,c,z}));let key=z.r+(z.alt?'A':'N');strata[key]=(strata[key]??0)+1}
console.log({k,syndromes:tab.size,strata})}
function mixed(T,mode){let n=T.length,dp=Array(n+1).fill(Infinity),ch=[];dp[n]=0;for(let i=n-1;i>=0;i--){if(!T[i]){dp[i]=dp[i+1];ch[i]={n:1,wt:0}}for(let l=1;l<=n-i;l*=2){let f=T.slice(i,i+l),wt=f.reduce((a,b)=>a+b,0);if(!wt)continue;let p=cert(f,'affine');let opts=[];if(mode==='mixed'&&p)opts.push({type:'quotient',p,wt,n:l,cost:1});for(let d=1;d<=2;d++){if(d===2&&l>64)continue;let z=moment(f,d);if(z.bound>wt)throw Error('invalid bound');if(z.bound===wt)opts.push({type:'moment'+d,n:l,wt,r:z.r,alt:z.alt,cost:mode==='bits'?z.cost:1})}
if(mode==='bits')opts.push({type:'raw',n:l,wt,cost:l});for(let obj of opts)if(obj.cost+dp[i+l]<dp[i]){dp[i]=obj.cost+dp[i+l];ch[i]=obj}}}let parts=[];for(let i=0;i<n;){const x=ch[i];if(!x)throw Error('no cover');if(x.wt)parts.push({i,...x});i+=x.n}return {cost:dp[0],parts}}
for(let target of [15204131,59300779,162099383,191913031]){let z=local(target),a=mixed(z.tail,'mixed'),b=mixed(z.tail,'moments'),c=mixed(z.tail,'bits');console.log({target,old:dp(z.tail,'affine').cost,mixed:a.cost,moments:b.cost,bits:c.cost,mixedParts:a.parts.map(({i,n,type,wt,r,alt})=>({i,n,type,wt,r,alt})),bitSavings:c.parts.filter(x=>x.type!=='raw'&&x.cost<x.n)})}
