"use strict";
function replay(n){
 // A triangular index encoded directly, with a mask for the cut boundary of each edge.
 const edges=[], em=Array.from({length:n},()=>Array(n));
 for(let j=1;j<n;j++)for(let i=0;i<j;i++){const k=edges.length;edges.push([i,j]);em[i][j]=em[j][i]=1<<k;}
 const m=edges.length,S=1<<m, s=new Int32Array(S);
 function perm(a,used){if(a.length===n){const e=[];for(let i=0;i<n-1;i++)e.push([em[a[i]][a[i+1]],a[i]<a[i+1]?1:-1]);function rec(i,v,b){if(i===e.length){s[v]+=b;return}rec(i+1,v,b);rec(i+1,v|e[i][0],b*e[i][1]);}rec(0,0,1);return}
 for(let i=0;i<n;i++)if(!(used>>i&1)){a.push(i);perm(a,used|1<<i);a.pop();}}
 perm([],0);
 let gcd=0,den=2**(n-1);function G(a,b){while(b){[a,b]=[b,a%b];}return Math.abs(a)}
 for(const u of s) gcd=G(gcd,u);
 const d=G(gcd,den),scale=den/d;
 const R=Uint8Array.from(s,x=>x/d&1), J=Uint8Array.from(R);
 for(let i=0;i<m;i++)for(let j=0;j<S;j++)if(!(j>>i&1))J[j]^=J[j|1<<i];
 const degrees={};let C=new Uint8Array(1<<n);
 for(let j=0;j<S;j++){if(J[j]){const T=edges.filter((v,i)=>j>>i&1);degrees[T.length]=(degrees[T.length]||0)+1;}
 if(R[j]){let h=0;for(let i=0;i<m;i++)if(j>>i&1) h^=(1<<edges[i][0])|(1<<edges[i][1]); C[h]^=1;}}
 const target=n-(n%2?1:2), fact=Array.from({length:n},(_,i)=>i+1).reduce((a,b)=>a*b,1);
 if(scale!==(1<<(n-(n%2?2:3)))||degrees[target]!==fact/2||Object.keys(degrees).length!==1)throw Error('bad');
 if(n>=4&&C.some(x=>x))throw Error('cut top digit survived');
 return [n,scale,degrees,C.reduce((a,b)=>a+b,0)];
}
for(let n=3;n<=6;n++)console.log(replay(n));

function H(n,A){
 let E=Array(n).fill(0);for(const [i,j] of A)E[i]|=1<<j;
 let o=0;
 function run(path,mask){if(path.length===n){o++;return;}
 for(let i=0;i<n;i++)if(!(mask>>i&1)&&(!path.length||E[path.at(-1)]>>i&1)){path.push(i);run(path,mask|1<<i);path.pop();}}
 run([],0);return o;
}
const tri=[[0,1],[1,2],[2,0]],rev=tri.map(([a,b])=>[b,a]);
function attach(core,masks){const a=core.slice();
 for(let j=0;j<masks.length;j++)for(let i=0;i<3;i++)a.push(masks[j]>>i&1?[j+3,i]:[i,j+3]);
 if(masks.length===2)a.push([3,4]);return a;}
for(let i=0;i<8;i++){
 const a=H(4,attach(tri,[i])),b=H(4,attach(rev,[i]));if(a!==b||a!==(i===0||i===7?3:5))throw Error("1 port");
}
const two=[H(5,attach(tri,[1,2])),H(5,attach(rev,[1,2]))];
if(two.toString()!=="11,13")throw Error("2 ports");
console.log(two);

function switchingSolutions(n,gs){
 const pairs=[],e=Array.from({length:n},()=>Array(n));
 for(let j=1;j<n;j++)for(let i=0;i<j;i++){e[i][j]=e[j][i]=pairs.length;pairs.push([i,j]);}
 const k=pairs.length+gs.length*(n-1), rows=new Map();let rank=0;
 const p=i=>1n<<BigInt(i), rhs=p(k);
 for(let h=0;h<gs.length;h++)for(const [i,j] of pairs){const g=gs[h]; let r=p(e[i][j])^p(e[g[i]][g[j]])^(g[i]>g[j]?rhs:0n);
 if(i)r^=p(pairs.length+h*(n-1)+i-1);if(j)r^=p(pairs.length+h*(n-1)+j-1);
 let inserted=false;for(let s=k-1;s>=0;s--)if(r&p(s)){if(rows.has(s))r^=rows.get(s);else{rows.set(s,r);rank++;inserted=true;break;}}
 if(!inserted&&r===rhs)return 0;
 }
 return 2**(k-rank-(n-1));
}
const gen=(n,d)=>Array.from({length:d},(_,i)=>Array.from({length:n},(_,j)=>j^(1<<i)));
if(switchingSolutions(4,gen(4,1))!==4||switchingSolutions(4,gen(4,2))===0||switchingSolutions(8,gen(8,3))!==0)throw Error("switching no-go replay");
console.log("Fixed-point-free involution count and rank-two/rank-three separation checked.");
