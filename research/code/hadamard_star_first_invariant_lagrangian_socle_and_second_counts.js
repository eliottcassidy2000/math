{ // complex u-coordinate model
const pop=x=>{let n=0;while(x){x&=x-1;n++}return n};
const S=[];for(let t=1;t<32;t++)if(pop(t)>=3)S.push({t,s:t|(pop(t)%2?32:0)});
const canon=(x,s)=>x&(s&-s)?x^s:x;
const v=(t,x)=>{let i=S.findIndex(z=>z.t===t);return BigInt(canon(x,S[i].s))<<BigInt(6*i)};
function dot(x,y){let a=0;for(let i=0;i<S.length;i++)a^=pop(Number(((x&y)>>BigInt(6*i))&63n))&1;return a}
function N(x,a,b){let y=0n,mask=(1<<a)|(1<<b);for(let i=0;i<S.length;i++){let {t,s}=S[i];if((t&mask)!==mask)continue;let u=Number((x>>BigInt(6*i))&63n);if(pop(u&mask)%2)y^=BigInt(canon(mask,s))<<BigInt(6*i)}return y}
function rank(B){let p=new Map;for(let x of B){while(x){let j=x.toString(2).length;if(!p.has(j)){p.set(j,x);break}x^=p.get(j)}}return p.size}
function basis10(L){let B=[],p=new Map;for(let x of L){while(x){let j=31-Math.clz32(x);if(!p.has(j)){p.set(j,x);B.push(x);break}x^=p.get(j)}}return B}
function span(B){let L=[0];for(let x of B)L=L.concat(L.map(y=>x^y));return L}
function dot10(a,b){return pop(a&b)%2}
function lift(B,x){let y=0n;for(let j=0;j<B.length;j++)if(x>>j&1)y^=B[j];return y}
let top=[];for(let a=0;a<5;a++)for(let b=a+1;b<5;b++){let mask=(1<<a)|(1<<b),z=0n;for(let {t} of S)if((t&mask)===mask)z^=v(t,mask);top.push(z)}if(rank(top)!==9)throw Error("top");
let fixed=[v(7,3)^v(31,3),v(7,5)^v(31,5),v(15,3)^v(23,3),v(15,5)^v(23,5)];
let types=[3,5,6,24],groups=types.map(()=>[]);
for(let {t,s} of S)if((t&7)!==7){let mask=pop(t&7)===2?t&7:24;if(pop(t)%2===0){fixed.push(v(t,mask));continue;}
 let dual=0;for(let a=0;a<6&&!dual;a++)for(let b=a+1;b<6;b++){let x=(1<<a)|(1<<b);if((x&s)===x&&pop(x&mask)%2){dual=x;break}}groups[types.indexOf(mask)].push([v(t,mask),v(t,dual)]);
}
groups[3].push([v(31,24),v(31,40)]);
if(String(groups.map(x=>x.length))!=="2,2,2,4"||fixed.length!==7)throw Error("groups");
let X=groups.flat().map(x=>x[0]),Y=groups.flat().map(x=>x[1]);for(let i=0;i<10;i++)for(let j=0;j<10;j++)if(dot(X[i],Y[j])!==(i===j?1:0)||dot(X[i],X[j])||dot(Y[i],Y[j]))throw Error("basis");
let Ws=new Map;
for(let last of [3,5,9]){
 let M=[3,12,48,15<<6,last<<6],U=span(M),all=new Map([["0",[0]]]);
 for(let x of U){if(!x)continue;for(let W of [...all.values()])if(!W.includes(x)){let z=W.concat(W.map(y=>y^x)).sort((a,b)=>a-b);all.set(z.join(","),z)}}
 for(let [k,W] of all)Ws.set(k,W);
}
let dist={},dimDist={},total=0;
for(let W of Ws.values()){
 let w=basis10(W),d=w.length,dual=[],ann=[];
 for(let a=0;a<1<<10;a++){let p=0;for(let i=0;i<d;i++)p|=dot10(a,w[i])<<i;if(!p)ann.push(a);else if(!(p&(p-1))&&!dual[31-Math.clz32(p)])dual[31-Math.clz32(p)]=a;}
 ann=basis10(ann);if(ann.length!==10-d||dual.length!==d)throw Error("dual");
 let V=ann.map(a=>lift(X,a)),U=w.map(a=>lift(Y,a)),Z=dual.map(a=>lift(X,a));
 let pairs=[];for(let i=0;i<d;i++)for(let j=i;j<d;j++)pairs.push([i,j]);
 for(let s=0;s<1<<pairs.length;s++){
  let G=U.slice();for(let k=0;k<pairs.length;k++)if(s>>k&1){let[i,j]=pairs[k];G[i]^=Z[j];if(i!==j)G[j]^=Z[i];}
  let L=fixed.concat(V,G),a=26-rank(L.concat(top));dist[a]=(dist[a]||0)+1;total++;dimDist[d]=(dimDist[d]||0)+1;
  if(s===0){if(rank(L)!==17)throw Error("dim");for(let x of L){for(let y of L)if(dot(x,y))throw Error("pair");let ops=[N(x,0,1),N(x,0,2),N(x,1,2),N(x,3,4)];if(ops.some(y=>rank(L.concat([y]))!==17))throw Error("inv");}}
 }
}
if(total!==222615)throw Error("count");
function lag(d){let a=1n;for(let i=1;i<=d;i++)a*=1n+(1n<<BigInt(i));return a;}
let second=0n;for(let a in dist)second+=BigInt(dist[a])*lag(8+Number(a));
console.log({Ws:Ws.size,dist,dimDist,total,second:String(second)});
}
{ // arithmetic deck-root monic model
const pop=x=>{let s=0;while(x){x&=x-1;s++}return s};let blocks=[];
function diff(i,j){if(i===j)throw Error();if(i===0)return 1^diff(j,i);if(j===0)return i===4?3:0;if(i>j)return 1^diff(j,i);if(j===4)return 4;return i===1?(j===2?12:20):36}
for(let mask=1;mask<16;mask++){let I=[1,2,3,4].filter((_,i)=>mask>>i&1);for(let deck=0;deck<2;deck++){
 let raw=deck?[0,...I]:I.slice();if(raw.length<3)continue;let roots=raw.slice(),omit=-1,rd;
 if(roots.length%2===0){omit=roots.pop();rd=(i,j)=>diff(roots[j],roots[i])^diff(omit,roots.find((_,k)=>k!==i&&k!==j));}else rd=(i,j)=>diff(roots[i],roots[j]);
 let n=roots.length,d=n-1,B=Array.from({length:d},(_,i)=>Array.from({length:d},(_,j)=>i===j?Array.from({length:n},(_,k)=>k===i?0:rd(i,k)).reduce((a,b)=>a^b,0):rd(j,i)));
 let M=B.map((r,i)=>r.map((_,j)=>B.reduce((a,row,k)=>k===i?a:a^row[j],0)));blocks.push({mask,deck,d,M,raw,roots,omit});
}}
function get(m,d){return blocks.findIndex(b=>b.mask===m&&b.deck===d)}
function v(m,d,x){return BigInt(x)<<BigInt(4*get(m,d))}
function rank(B){let piv=new Map;for(let x of B){while(x){let k=x.toString(2).length;if(!piv.has(k)){piv.set(k,x);break}x^=piv.get(k)}}return piv.size}
function pairing(x,y){let out=0;for(let i=0;i<blocks.length;i++){let a=Number(x>>BigInt(i*4)&15n),b=Number(y>>BigInt(i*4)&15n);out^=(pop(a)*pop(b)+pop(a&b))%2;}return out}
function action(x,k){let y=0n;for(let i=0;i<blocks.length;i++){let z=Number(x>>BigInt(i*4)&15n),b=blocks[i];let w=b.M.reduce((s,row,ii)=>s|((row.reduce((a,v,j)=>a^((z>>j&1)*(v>>k&1)),0))<<ii),0);y|=BigInt(w)<<BigInt(i*4);}return y}
function classP(b,j){if(j===b.omit)return 0;let k=b.roots.indexOf(j);if(k<0)throw Error("not root");return k===b.d?(1<<b.d)-1:1<<k}
let S=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++){let z=0n;for(let b of blocks)if(b.raw.includes(i)&&b.raw.includes(j))z^=v(b.mask,b.deck,classP(b,i)^classP(b,j));S.push(z);}
if(rank(S)!==9)throw Error("top");
let fixed=[v(3,1,1),v(5,1,1),v(6,1,1),v(7,0,1)^v(7,1,3),v(7,0,2)^v(7,1,2),v(15,0,1)^v(15,1,12),v(15,0,2)^v(15,1,10)];
let mult=[[v(9,1,1),v(9,1,2)],[v(10,1,1),v(10,1,2)],[v(12,1,1),v(12,1,2)],[v(15,1,1),v(15,1,14)]],planes=[];
for(let m of [11,13,14])planes.push([v(m,0,3),v(m,0,1)],[v(m,1,1),v(m,1,2)]);
function lift(B,x){let z=0n;for(let i=0;i<B.length;i++)if(x>>i&1)z^=B[i];return z}
function basis6(B){let P=new Map;for(let x of B){while(x){let k=31-Math.clz32(x);if(!P.has(k)){P.set(k,x);break}x^=P.get(k)}}return [...P.values()]}
let counts={},table=[],twistCounts={};const twistAssignments=[[0,0,0,1],[0,0,1,2],[0,1,0,2],[1,0,0,2],[1,2,4,8]];
for(let part of [[[0,1],[2,3]],[[0,2],[1,3]],[[0,3],[1,2]]])for(let w of [0,3,5,6]){
 let L=fixed.slice();for(let [i,j] of part)for(let k=0;k<2;k++)L.push(mult[i][k]^mult[j][k]);
 let W=0;for(let i=0;i<3;i++)if(w>>i&1)W|=3<<(2*i);
 let vert=[];for(let x=1;x<64;x++)if(pop(x&W)%2===0)vert.push(x);
 for(let a of basis6(vert))L.push(lift(planes.map(p=>p[0]),a));if(W)L.push(lift(planes.map(p=>p[1]),W));
 if(rank(L)!==17)throw Error("rank");for(let x of L){for(let y of L)if(pairing(x,y))throw Error("iso");for(let k=0;k<6;k++)if(rank(L.concat([action(x,k)]))!==17)throw Error("inv");}
 let a=26-rank(L.concat(S));for(let T of twistAssignments){let good=true;for(let k=0;k<4;k++){for(let x of L){let y=0n;for(let i=0;i<blocks.length;i++){let z=0;for(let j=0;j<4;j++)if(blocks[i].mask>>j&1)z^=T[j];if(z>>k&1)y|=(x>>BigInt(4*i)&15n)<<BigInt(4*i);}if(rank(L.concat(y))!==17){good=false;break}}if(!good)break;}if(good){let key=T.join(',');if(!twistCounts[key])twistCounts[key]={};twistCounts[key][a]=(twistCounts[key][a]||0)+1;}}counts[a]=(counts[a]||0)+1;table.push({part,w,a});
}
function lag(d){let x=1n;for(let i=1;i<=d;i++)x*=1n+(1n<<BigInt(i));return x}
let second=0n;for(let a in counts)second+=BigInt(counts[a])*lag(8+Number(a));
console.log({counts,twistCounts,table,second:String(second)});
}