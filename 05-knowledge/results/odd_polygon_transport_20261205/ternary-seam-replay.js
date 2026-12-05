"use strict";
const assert=(b,msg)=>{if(!b)throw Error(msg)};
const reverse=out=>out.map((s,i)=>((1<<out.length)-1)^(1<<i)^s);
function profile(out,r){const n=out.length,N=1<<n,A=new Int32Array(N*n),B=new Int32Array(N*n);let hs=new Int32Array(N);hs[0]=1;for(let i=0;i<n;i++)A[(1<<i)*n+i]=1;B[(1<<r)*n+r]=1;for(let s=1;s<N;s++)for(let i=0;i<n;i++){const p=A[s*n+i],q=B[s*n+i];hs[s]+=p;if(!p&&!q)continue;for(let w=out[i]&~s;w;w&=w-1){let t=w&-w,j=31-Math.clz32(t);A[(s|t)*n+j]+=p;B[(s|t)*n+j]+=q}}
let E=0,O=0;for(let s=1;s<N;s++){let u=0;for(let i=0;i<n;i++)u+=B[s*n+i];if(u){let z=s,b=0;while(z){z&=z-1;b^=1}if(b)O+=u*hs[(N-1)^s];else E+=u*hs[(N-1)^s]}}return [hs[N-1],E+O,E-O,E,O]}
function merge(U,V,r,s){let n=U.length,m=V.length;const out=U.map((u,i)=>u|(((1<<m)-1)<<n));out.push(...V.map(v=>v<<n));out[r]^=1<<(s+n);out[s+n]|=1<<r;return out}
function from(n,k){const out=Array(n).fill(0);let l=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,l++)if(k>>l&1)out[i]|=1<<j;else out[j]|=1<<i;return out}
function cases(){const found={};let next=[];for(let n=3;n<=5;n++)for(let k=0;k<1<<(n*(n-1)/2);k++){const U=from(n,k);for(let r=0;r<n;r++){const [h,p,q]=profile(U,r);if([5,41].includes(h)&&p*p-q*q===(h-1)**2){if(!found[h])found[h]=[];if(found[h].length>=3)continue;const V=rotate(U);function rotate(W){return reverse(W)}const X=merge(U,V,r,r);found[h].push({U,r,p,q,profiles:X.map((_,s)=>profile(X,s))});}}}return found}function S(out,r){const n=out.length, c=Array(Math.floor((n-1)/2)+2).fill(0),full=((1<<n)-1)^(1<<r);
function f(last,used,k){if(used===full&&k)c[k]++;if((last===-1||last!==r&&(out[last]>>r&1))&&k+1<c.length)f(r,used,k+1);for(let v=0;v<n;v++)if(v!==r&&!(used>>v&1)&&(last===-1||out[last]>>v&1))f(v,used|1<<v,k)}
f(-1,0,0);return c;
}
function inflate(U,r,k){const n=U.length+k-1,groups=[...Array(U.length)].map((_,i)=>i<r?[i]:i===r?Array.from({length:k},(_,j)=>i+j):[i+k-1]);const A=Array(n).fill(0);for(let i=0;i<U.length;i++)for(const u of groups[i])for(let j=0;j<U.length;j++)for(const v of groups[j])if((i===j&&u<v)||((U[i]>>j)&1))A[u]|=1<<v;return A}
const U=[10,32,3,6,15,29], V=[10,32,35,6,15,25],r=0;
assert(S(U,r).join()==="0,27,21,4","lower skeleton profile");
assert(S(V,r).join()==="0,29,21,4","upper skeleton profile");
assert(U.every((u,i)=>(u^V[i])===(i===2?32:i===5?4:0)),"one ordinary arc");
const heights=[];for(let k=1;k<=9;k++){const L=4*3**k+9*2**k-3;assert(profile(inflate(U,r,k),0)[0]===L&&profile(inflate(V,r,k),0)[0]===L+2,"verify by independent subset DP");heights.push({k,L,U:L+2})}
const remainders=Array.from({length:6},(_,k)=>{const L=4*3**k+9*2**k-3;return [L%7,(L+2)%7]});
const census={};for(let n=5;n<=6;n++){const m=n*(n-1)/2,f=Array.from({length:1<<m},(_,k)=>S(from(n,k),0));const bins={};for(let k=0;k<f.length;k++)if(f[k][3])for(let e=0;e<m;e++)if(!(k>>e&1)){let v=f[k|1<<e],u=f[k];if(v[3]===u[3]&&v[2]===u[2]&&v[1]!==u[1]){let d=Math.abs(v[1]-u[1]);bins[d]=(bins[d]??0)+1;}}census[n]=bins}
assert(JSON.stringify(census)==='{"5":{"4":24},"6":{"2":960,"4":720,"6":240}}',"census");
const result={heights,remainders,census};
const chain=[[20,57,2,5,12,29],[20,49,2,7,12,29],[20,49,18,7,8,29],[20,57,18,5,8,29]];
const rail=[[40,49,3,6,13,28],[40,49,3,38,13,20]];
function sig(U){return S(U,0).slice(1).join(",")}
assert(chain.map(sig).join(";")==="27,21,4;29,21,4;31,21,4;23,18,4","same-roster square profiles");
assert(rail.map(sig).join(";")==="43,45,12;45,45,12","133 rail profiles");
function flip(U,V,i,j){assert(U.every((u,l)=>(u^V[l])===(l===i?1<<j:l===j?1<<i:0)),"one-arc switch");}
flip(chain[0],chain[1],1,3);flip(chain[1],chain[2],2,4);flip(chain[0],chain[3],2,4);flip(chain[3],chain[2],1,3);flip(rail[0],rail[1],3,5);
for(let k=1;k<=8;k++){const w=3**k,z=2**k;const vals=[4*w+9*z-3,4*w+9*z-1,4*w+9*z+1,4*w+6*z-1,12*w+9*z-11,12*w+9*z-9];const boards=[...chain,...rail];assert(boards.map(U=>profile(inflate(U,0,k),0)[0]).every((h,i)=>h===vals[i]),"independent DP for the four corners and rail");}
result.chain=chain;result.rail=rail;
console.log(JSON.stringify(result,null,2));
