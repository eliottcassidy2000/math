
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
for(let target of [15204131,59300779,162099383,191913031]){let z=local(target);let h={};for(let mode of ["const","quad","coord","affine"])h[mode]=dp(z.tail,mode);console.log({target,s:z.s,e:z.e,v:z.v,last:z.last,ones:z.tail.reduce((a,b)=>a+b,0),G:z.G,costs:Object.fromEntries(Object.entries(h).map(([k,v])=>[k,v.cost])),affine:h.affine.parts});}

let zcheck=local(191913703);if(zcheck.last!==238)throw Error('max local record');
